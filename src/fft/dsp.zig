//! 2D FFT、频谱搬移和常用窗函数。

const std = @import("std");
const fft_utils = @import("utils.zig");
const fft_plan = @import("plan.zig");
const fft_r2c = @import("fft_r2c.zig");
const fft_ifft = @import("ifft.zig");
const fft_inplace = @import("fft_inplace.zig");
const batch_simd = @import("batch_simd.zig");

const Complex = std.math.Complex;

pub const Error = error{ InvalidSize, BufferSizeMismatch, OutOfMemory };

/// 对称窗（分母 n-1，与 NumPy/MATLAB 默认一致）。
pub const Window = enum { rectangular, hann, hamming, blackman, blackman_harris };

/// 填充对称窗（分母 n-1，与 NumPy/MATLAB 默认一致）。n=1 时值为 1。
pub fn window(comptime T: type, kind: Window, out: []T) void {
    const n = out.len;
    if (n == 0) return;
    if (n == 1) {
        out[0] = @as(T, 1.0);
        return;
    }
    if (kind == .rectangular) {
        @memset(out, @as(T, 1.0));
        return;
    }

    const denom: f64 = @floatFromInt(n - 1);
    for (0..n) |i| {
        const x: f64 = 2.0 * std.math.pi * @as(f64, @floatFromInt(i)) / denom;
        const value: f64 = switch (kind) {
            .rectangular => 1.0,
            .hann => 0.5 - 0.5 * @cos(x),
            .hamming => 0.54 - 0.46 * @cos(x),
            .blackman => 0.42 - 0.5 * @cos(x) + 0.08 * @cos(2.0 * x),
            .blackman_harris => 0.35875 - 0.48829 * @cos(x) + 0.14128 * @cos(2.0 * x) - 0.01168 * @cos(3.0 * x),
        };
        out[i] = @floatCast(value);
    }
}

fn besselI0(x: f64) f64 {
    const y = x * x / 4.0;
    var sum: f64 = 1.0;
    var term: f64 = 1.0;
    var k: usize = 1;
    while (k < 64) : (k += 1) {
        term *= y / (@as(f64, @floatFromInt(k)) * @as(f64, @floatFromInt(k)));
        sum += term;
        if (term < sum * 1e-16) break;
    }
    return sum;
}

/// Kaiser 窗（对称，beta 常用 8.6）。
pub fn kaiserWindow(comptime T: type, out: []T, beta: f64) void {
    const n = out.len;
    if (n == 0) return;
    if (n == 1) {
        out[0] = @as(T, 1.0);
        return;
    }
    const denom: f64 = @floatFromInt(n - 1);
    const denom_beta = besselI0(beta);
    for (0..n) |i| {
        const z = 2.0 * @as(f64, @floatFromInt(i)) / denom - 1.0;
        const arg = beta * @sqrt(@max(0.0, 1.0 - z * z));
        out[i] = @floatCast(besselI0(arg) / denom_beta);
    }
}

fn rotateLeft(comptime T: type, items: []T, amount: usize) void {
    if (items.len <= 1) return;
    const k = amount % items.len;
    if (k == 0) return;
    std.mem.reverse(T, items[0..k]);
    std.mem.reverse(T, items[k..]);
    std.mem.reverse(T, items);
}

/// 一维 fftshift：把零频移到中心（等价于左移 N/2）。
pub fn fftShift(comptime T: type, items: []T) void {
    rotateLeft(T, items, items.len / 2);
}

/// 一维 ifftshift：fftShift 的逆。
pub fn ifftShift(comptime T: type, items: []T) void {
    rotateLeft(T, items, items.len - items.len / 2);
}

fn shiftRows(comptime T: type, data: []Complex(T), rows: usize, cols: usize, left: bool) void {
    const amount = if (left) cols / 2 else cols - cols / 2;
    for (0..rows) |r| rotateLeft(Complex(T), data[r * cols .. (r + 1) * cols], amount);
}

/// 二维 fftshift：两个轴都左移 N/2。
pub fn fftShift2d(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), rows: usize, cols: usize) Error!void {
    if (rows == 0 or cols == 0 or data.len != rows * cols) return error.InvalidSize;
    shiftRows(T, data, rows, cols, true);

    const column = try allocator.alloc(Complex(T), rows);
    defer allocator.free(column);
    for (0..cols) |c| {
        for (0..rows) |r| column[r] = data[r * cols + c];
        rotateLeft(Complex(T), column, rows / 2);
        for (0..rows) |r| data[r * cols + c] = column[r];
    }
}

/// 二维 ifftshift：两个轴都做 ifftshift。
pub fn ifftShift2d(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), rows: usize, cols: usize) Error!void {
    if (rows == 0 or cols == 0 or data.len != rows * cols) return error.InvalidSize;
    shiftRows(T, data, rows, cols, false);

    const column = try allocator.alloc(Complex(T), rows);
    defer allocator.free(column);
    for (0..cols) |c| {
        for (0..rows) |r| column[r] = data[r * cols + c];
        rotateLeft(Complex(T), column, rows - rows / 2);
        for (0..rows) |r| data[r * cols + c] = column[r];
    }
}

/// 实数二维 FFT：输入 rows×cols，输出 rows×(cols/2+1) 的紧凑复数谱。
pub fn rfft2d(
    comptime T: type,
    allocator: std.mem.Allocator,
    input: []const T,
    output: []Complex(T),
    rows: usize,
    cols: usize,
) Error!void {
    if (rows == 0 or cols == 0 or input.len != rows * cols) return error.InvalidSize;
    const bins = cols / 2 + 1;
    if (output.len != rows * bins) return error.BufferSizeMismatch;

    for (0..rows) |r| {
        try fft_r2c.fftR2CComplex(
            T,
            allocator,
            input[r * cols .. (r + 1) * cols],
            output[r * bins .. (r + 1) * bins],
            null,
        );
    }

    var plan = try fft_plan.Plan(T).init(allocator, rows);
    defer plan.deinit();
    const column = try allocator.alloc(Complex(T), rows);
    defer allocator.free(column);
    for (0..bins) |c| {
        for (0..rows) |r| column[r] = output[r * bins + c];
        try plan.transform(column);
        for (0..rows) |r| output[r * bins + c] = column[r];
    }
}

fn ifftColumns(
    comptime T: type,
    allocator: std.mem.Allocator,
    data: []Complex(T),
    rows: usize,
    cols: usize,
) Error!void {
    var plan = try fft_plan.Plan(T).init(allocator, rows);
    defer plan.deinit();
    const column = try allocator.alloc(Complex(T), rows);
    defer allocator.free(column);
    const scale = @as(T, 1.0) / @as(T, @floatFromInt(rows));

    for (0..cols) |c| {
        for (0..rows) |r| column[r] = data[r * cols + c];
        for (column) |*v| v.im = -v.im;
        try plan.transform(column);
        for (column) |*v| {
            v.re *= scale;
            v.im = -v.im * scale;
        }
        for (0..rows) |r| data[r * cols + c] = column[r];
    }
}

/// 实数二维逆 FFT：input 为 rows×(cols/2+1) 紧凑谱，输出 rows×cols 实数。
pub fn irfft2d(
    comptime T: type,
    allocator: std.mem.Allocator,
    input: []const Complex(T),
    output: []T,
    rows: usize,
    cols: usize,
) Error!void {
    if (rows == 0 or cols == 0 or output.len != rows * cols) return error.InvalidSize;
    const bins = cols / 2 + 1;
    if (input.len != rows * bins) return error.BufferSizeMismatch;

    const work = try allocator.alloc(Complex(T), rows * bins);
    defer allocator.free(work);
    @memcpy(work, input);

    try ifftColumns(T, allocator, work, rows, bins);
    _ = try ifftBatchReal(T, allocator, work, output, cols);
}

/// 原地二维复数 FFT。data 按行优先排列，rows×cols。
pub fn fft2d(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), rows: usize, cols: usize) Error!void {
    if (rows == 0 or cols == 0 or data.len != rows * cols) return error.InvalidSize;

    var row_plan = try fft_plan.Plan(T).init(allocator, cols);
    defer row_plan.deinit();
    var col_plan = try fft_plan.Plan(T).init(allocator, rows);
    defer col_plan.deinit();

    for (0..rows) |r| {
        try row_plan.transform(data[r * cols .. (r + 1) * cols]);
    }

    const column = try allocator.alloc(Complex(T), rows);
    defer allocator.free(column);
    for (0..cols) |c| {
        for (0..rows) |r| column[r] = data[r * cols + c];
        try col_plan.transform(column);
        for (0..rows) |r| data[r * cols + c] = column[r];
    }
}

/// 原地二维逆 FFT：conj → fft2d → conj / (rows*cols)。
pub fn ifft2d(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), rows: usize, cols: usize) Error!void {
    if (rows == 0 or cols == 0 or data.len != rows * cols) return error.InvalidSize;

    for (data) |*v| v.im = -v.im;
    try fft2d(T, allocator, data, rows, cols);
    const scale = @as(T, 1.0) / @as(T, @floatFromInt(rows * cols));
    for (data) |*v| {
        v.re *= scale;
        v.im = -v.im * scale;
    }
}

/// 批量处理连续的等长复数 FFT：data 按 n 个一组切分。
pub fn fftBatch(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), n: usize) Error!usize {
    if (n == 0 or data.len % n != 0) return error.InvalidSize;
    const count = data.len / n;
    if (count == 0) return 0;

    var done: usize = 0;
    if (count >= 4 and n >= 64 and n <= 1024 and fft_utils.isPowerOfFour(n)) {
        done = try batch_simd.fftBatchSimd(T, allocator, data, n);
    }
    if (done == count) return count;

    var plan = try fft_plan.Plan(T).init(allocator, n);
    defer plan.deinit();
    for (done..count) |i| {
        try plan.transform(data[i * n .. (i + 1) * n]);
    }
    return count;
}

/// 批量逆 FFT：conj → plan.transform → conj / n。
pub fn ifftBatch(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), n: usize) Error!usize {
    if (n == 0 or data.len % n != 0) return error.InvalidSize;
    const count = data.len / n;
    if (count == 0) return 0;

    var plan = try fft_plan.Plan(T).init(allocator, n);
    defer plan.deinit();
    const scale = @as(T, 1.0) / @as(T, @floatFromInt(n));

    for (0..count) |i| {
        const block = data[i * n .. (i + 1) * n];
        for (block) |*v| v.im = -v.im;
        try plan.transform(block);
        for (block) |*v| {
            v.re *= scale;
            v.im = -v.im * scale;
        }
    }
    return count;
}

/// 批量实数 FFT：每个块输出 `n/2+1` 个复数 bin，按块连续排列。
pub fn fftBatchReal(
    comptime T: type,
    allocator: std.mem.Allocator,
    input: []const T,
    output: []Complex(T),
    n: usize,
) Error!usize {
    if (n == 0 or input.len % n != 0) return error.InvalidSize;
    const blocks = input.len / n;
    if (blocks == 0) return 0;
    const bins = n / 2 + 1;
    if (output.len < blocks * bins) return error.BufferSizeMismatch;

    for (0..blocks) |i| {
        try fft_r2c.fftR2CComplex(
            T,
            allocator,
            input[i * n .. (i + 1) * n],
            output[i * bins .. (i + 1) * bins],
            null,
        );
    }
    return blocks;
}

fn fillFrameFromRealBins(comptime T: type, src: []const Complex(T), frame: []Complex(T)) void {
    const n = frame.len;
    const bins = n / 2 + 1;
    frame[0] = src[0];
    for (1..bins) |k| frame[k] = src[k];
    if (n % 2 == 0) {
        frame[n / 2].im = @as(T, 0.0);
        for (1..n / 2) |k| {
            frame[n - k] = Complex(T){ .re = src[k].re, .im = -src[k].im };
        }
    } else {
        for (1..bins) |k| {
            frame[n - k] = Complex(T){ .re = src[k].re, .im = -src[k].im };
        }
    }
}

/// 批量逆实数 FFT：input 为每块 `n/2+1` 个 bin 的紧凑谱，输出实数块。
pub fn ifftBatchReal(
    comptime T: type,
    allocator: std.mem.Allocator,
    spec: []const Complex(T),
    out: []T,
    n: usize,
) Error!usize {
    if (n == 0) return error.InvalidSize;
    const bins = n / 2 + 1;
    if (spec.len == 0 or spec.len % bins != 0) return error.InvalidSize;
    const blocks = spec.len / bins;
    if (out.len < blocks * n) return error.BufferSizeMismatch;

    const frame = try allocator.alloc(Complex(T), n);
    defer allocator.free(frame);

    for (0..blocks) |i| {
        fillFrameFromRealBins(T, spec[i * bins .. (i + 1) * bins], frame);
        try fft_ifft.ifftInPlace(T, allocator, frame);
        for (0..n) |k| out[i * n + k] = frame[k].re;
    }
    return blocks;
}

pub const StftOptions = struct { center: bool = false };
pub const IstftOptions = struct { center: bool = false };

/// 短时傅里叶变换：只处理完整窗口，默认不做补零。
///
/// `out` 按帧优先排列，每帧 `bins = n_fft/2+1` 个复数。返回帧数。
pub fn stft(
    comptime T: type,
    allocator: std.mem.Allocator,
    input: []const T,
    win: []const T,
    n_fft: usize,
    hop: usize,
    out: []Complex(T),
) Error!usize {
    return stftWithOptions(T, allocator, input, win, n_fft, hop, out, .{});
}

/// 可选中点补零的 STFT：center=true 时两侧各补 n_fft/2 个零。
pub fn stftWithOptions(
    comptime T: type,
    allocator: std.mem.Allocator,
    input: []const T,
    win: []const T,
    n_fft: usize,
    hop: usize,
    out: []Complex(T),
    options: StftOptions,
) Error!usize {
    if (n_fft == 0 or hop == 0 or win.len != n_fft) return error.InvalidSize;

    const pad = if (options.center) n_fft / 2 else 0;
    const total = input.len + 2 * pad;
    if (total < n_fft) return error.InvalidSize;

    const bins = n_fft / 2 + 1;
    const frames = 1 + (total - n_fft) / hop;
    if (out.len < frames * bins) return error.BufferSizeMismatch;

    const frame = try allocator.alloc(T, n_fft);
    defer allocator.free(frame);

    for (0..frames) |f| {
        const start = f * hop;
        for (0..n_fft) |i| {
            const pos = start + i;
            const sample: T = if (pos < pad)
                0.0
            else blk: {
                const idx = pos - pad;
                break :blk if (idx < input.len) input[idx] else 0.0;
            };
            frame[i] = sample * win[i];
        }
        try fft_r2c.fftR2CComplex(T, allocator, frame, out[f * bins .. (f + 1) * bins], null);
    }
    return frames;
}

/// STFT 的逆：WOLA 重叠相加，按窗平方和归一化。返回实际样本数。
pub fn istft(
    comptime T: type,
    allocator: std.mem.Allocator,
    spec: []const Complex(T),
    win: []const T,
    n_fft: usize,
    hop: usize,
    out: []T,
) Error!usize {
    return istftWithOptions(T, allocator, spec, win, n_fft, hop, out, .{});
}

/// 可选裁掉中点补零的 ISTFT；center=true 时返回裁掉两侧 n_fft/2 后的样本数。
pub fn istftWithOptions(
    comptime T: type,
    allocator: std.mem.Allocator,
    spec: []const Complex(T),
    win: []const T,
    n_fft: usize,
    hop: usize,
    out: []T,
    options: IstftOptions,
) Error!usize {
    if (n_fft == 0 or hop == 0 or win.len != n_fft) return error.InvalidSize;
    const bins = n_fft / 2 + 1;
    if (spec.len == 0 or spec.len % bins != 0) return error.InvalidSize;

    const frames = spec.len / bins;
    const padded_len = (frames - 1) * hop + n_fft;
    const pad = if (options.center) n_fft / 2 else 0;
    if (padded_len < 2 * pad) return error.InvalidSize;
    const out_len = padded_len - 2 * pad;
    if (out.len < out_len) return error.BufferSizeMismatch;

    const padded = try allocator.alloc(T, padded_len);
    defer allocator.free(padded);
    @memset(padded, @as(T, 0.0));

    const denom = try allocator.alloc(T, padded_len);
    defer allocator.free(denom);
    @memset(denom, @as(T, 0.0));

    const frame = try allocator.alloc(Complex(T), n_fft);
    defer allocator.free(frame);

    for (0..frames) |f| {
        fillFrameFromRealBins(T, spec[f * bins .. (f + 1) * bins], frame);
        try fft_ifft.ifftInPlace(T, allocator, frame);

        const start = f * hop;
        for (0..n_fft) |i| {
            padded[start + i] += frame[i].re * win[i];
            denom[start + i] += win[i] * win[i];
        }
    }

    for (0..padded_len) |i| {
        if (denom[i] > 0) padded[i] /= denom[i];
    }
    @memcpy(out[0..out_len], padded[pad .. pad + out_len]);
    return out_len;
}

const expect = std.testing.expect;
const expectApproxEqAbs = std.testing.expectApproxEqAbs;

fn testReal2dVsComplex(comptime T: type, allocator: std.mem.Allocator, rows: usize, cols: usize) !void {
    const bins = cols / 2 + 1;
    const real = try allocator.alloc(T, rows * cols);
    defer allocator.free(real);
    const reference = try allocator.alloc(Complex(T), rows * cols);
    defer allocator.free(reference);
    const compact = try allocator.alloc(Complex(T), rows * bins);
    defer allocator.free(compact);

    var prng = std.Random.DefaultPrng.init(0x2D2D + rows * cols);
    const random = prng.random();
    for (real) |*v| v.* = @floatCast(random.float(f64) * 2.0 - 1.0);
    for (0..rows * cols) |i| reference[i] = .{ .re = real[i], .im = 0 };

    try fft2d(T, allocator, reference, rows, cols);
    try rfft2d(T, allocator, real, compact, rows, cols);

    const scale: T = (if (T == f32) 1e-4 else 1e-10) * @as(T, @floatFromInt(rows * cols));
    for (0..rows) |r| {
        for (0..bins) |c| {
            try expectApproxEqAbs(reference[r * cols + c].re, compact[r * bins + c].re, scale);
            try expectApproxEqAbs(reference[r * cols + c].im, compact[r * bins + c].im, scale);
        }
    }
}

fn testReal2dRoundTrip(comptime T: type, allocator: std.mem.Allocator, rows: usize, cols: usize) !void {
    const bins = cols / 2 + 1;
    const real = try allocator.alloc(T, rows * cols);
    defer allocator.free(real);
    const compact = try allocator.alloc(Complex(T), rows * bins);
    defer allocator.free(compact);
    const output = try allocator.alloc(T, rows * cols);
    defer allocator.free(output);

    var prng = std.Random.DefaultPrng.init(0x7E7E + rows * cols);
    const random = prng.random();
    for (real) |*v| v.* = @floatCast(random.float(f64) * 2.0 - 1.0);

    try rfft2d(T, allocator, real, compact, rows, cols);
    try irfft2d(T, allocator, compact, output, rows, cols);

    const scale: T = (if (T == f32) 1e-4 else 1e-10) * @as(T, @floatFromInt(rows * cols));
    for (0..rows * cols) |i| try expectApproxEqAbs(real[i], output[i], scale);
}

test "rfft2d matches complex fft2d f64" {
    try testReal2dVsComplex(f64, std.testing.allocator, 4, 8);
}
test "rfft2d matches complex fft2d f32" {
    try testReal2dVsComplex(f32, std.testing.allocator, 3, 5);
}
test "rfft2d/irfft2d round trip f64" {
    try testReal2dRoundTrip(f64, std.testing.allocator, 4, 8);
}
test "rfft2d/irfft2d round trip f32" {
    try testReal2dRoundTrip(f32, std.testing.allocator, 3, 5);
}

fn test2dVsDftGeneric(comptime T: type, rows: usize, cols: usize) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);

    const data = try allocator.alloc(Complex(T), rows * cols);
    defer allocator.free(data);
    const reference = try allocator.alloc(Complex(T), rows * cols);
    defer allocator.free(reference);

    var prng = std.Random.DefaultPrng.init(0x2D2D + rows * cols);
    const random = prng.random();
    for (0..rows * cols) |i| {
        const v = Complex(T){
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
        data[i] = v;
        reference[i] = v;
    }

    try fft2d(T, allocator, data, rows, cols);

    for (0..rows) |kr| {
        for (0..cols) |kc| {
            var re: f64 = 0.0;
            var im: f64 = 0.0;
            for (0..rows) |r| {
                for (0..cols) |c| {
                    const angle = -2.0 * std.math.pi *
                        (@as(f64, @floatFromInt(kr)) * @as(f64, @floatFromInt(r)) / @as(f64, @floatFromInt(rows)) +
                            @as(f64, @floatFromInt(kc)) * @as(f64, @floatFromInt(c)) / @as(f64, @floatFromInt(cols)));
                    const cw = @cos(angle);
                    const sw = @sin(angle);
                    const v = reference[r * cols + c];
                    re += @as(f64, v.re) * cw - @as(f64, v.im) * sw;
                    im += @as(f64, v.re) * sw + @as(f64, v.im) * cw;
                }
            }
            const scale = @as(f64, tolerance) * @as(f64, @floatFromInt(rows * cols));
            try expectApproxEqAbs(re, @as(f64, data[kr * cols + kc].re), scale);
            try expectApproxEqAbs(im, @as(f64, data[kr * cols + kc].im), scale);
        }
    }
}

test "fft2d matches direct 2D DFT f64 4x4" {
    try test2dVsDftGeneric(f64, 4, 4);
}
test "fft2d matches direct 2D DFT f32 4x8" {
    try test2dVsDftGeneric(f32, 4, 8);
}
test "fft2d matches direct 2D DFT f64 3x5" {
    try test2dVsDftGeneric(f64, 3, 5);
}

fn test2dRoundTripGeneric(comptime T: type, rows: usize, cols: usize) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-5) else @as(T, 1e-11);

    const data = try allocator.alloc(Complex(T), rows * cols);
    defer allocator.free(data);
    const original = try allocator.alloc(Complex(T), rows * cols);
    defer allocator.free(original);

    var prng = std.Random.DefaultPrng.init(0x5151 + rows * cols);
    const random = prng.random();
    for (0..rows * cols) |i| {
        data[i] = .{
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
        original[i] = data[i];
    }

    try fft2d(T, allocator, data, rows, cols);
    try ifft2d(T, allocator, data, rows, cols);

    const scale = tolerance * @as(T, @floatFromInt(rows * cols));
    for (0..rows * cols) |i| {
        try expectApproxEqAbs(original[i].re, data[i].re, scale);
        try expectApproxEqAbs(original[i].im, data[i].im, scale);
    }
}

test "fft2d/ifft2d round trip f64" {
    try test2dRoundTripGeneric(f64, 4, 8);
}
test "fft2d/ifft2d round trip f32" {
    try test2dRoundTripGeneric(f32, 8, 4);
}
test "fft2d/ifft2d round trip f64 3x5" {
    try test2dRoundTripGeneric(f64, 3, 5);
}

test "fftShift and ifftShift are inverses" {
    var even = [_]Complex(f64){
        .{ .re = 0, .im = 0 }, .{ .re = 1, .im = 0 },
        .{ .re = 2, .im = 0 }, .{ .re = 3, .im = 0 },
    };
    fftShift(std.math.Complex(f64), &even);
    try expect(even[0].re == 2 and even[1].re == 3 and even[2].re == 0 and even[3].re == 1);
    ifftShift(std.math.Complex(f64), &even);
    try expect(even[0].re == 0 and even[1].re == 1 and even[2].re == 2 and even[3].re == 3);

    var odd = [_]f32{ 0, 1, 2, 3, 4 };
    fftShift(f32, &odd);
    ifftShift(f32, &odd);
    for (0..odd.len) |i| try expect(odd[i] == @as(f32, @floatFromInt(i)));
}

test "fftShift2d moves quadrants" {
    const allocator = std.testing.allocator;
    var data = [_]Complex(f64){
        .{ .re = 0, .im = 0 }, .{ .re = 1, .im = 0 },
        .{ .re = 2, .im = 0 }, .{ .re = 3, .im = 0 },
        .{ .re = 4, .im = 0 }, .{ .re = 5, .im = 0 },
        .{ .re = 6, .im = 0 }, .{ .re = 7, .im = 0 },
    };
    // 2×4 行优先
    try fftShift2d(f64, allocator, &data, 2, 4);
    try ifftShift2d(f64, allocator, &data, 2, 4);
    for (0..data.len) |i| try expect(data[i].re == @as(f64, @floatFromInt(i)));
}

test "window endpoints and symmetry" {
    var hann: [5]f64 = undefined;
    window(f64, .hann, &hann);
    try expectApproxEqAbs(hann[0], 0.0, 1e-12);
    try expectApproxEqAbs(hann[4], 0.0, 1e-12);
    try expectApproxEqAbs(hann[1], hann[3], 1e-12);

    var rect: [3]f32 = undefined;
    window(f32, .rectangular, &rect);
    for (rect) |v| try expect(v == 1.0);
}

fn testStftCenteredGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);
    const n_fft: usize = 256;
    const hop: usize = 64;
    const input_len: usize = 1024;

    const input = try allocator.alloc(T, input_len);
    defer allocator.free(input);
    for (0..input_len) |i| {
        input[i] = @sin(2.0 * std.math.pi * @as(T, 9.0) * @as(T, @floatFromInt(i)) / @as(T, @floatFromInt(input_len)));
    }

    var win: [n_fft]T = undefined;
    window(T, .hamming, &win);

    const bins = n_fft / 2 + 1;
    const pad = n_fft / 2;
    const frames = 1 + (input_len + 2 * pad - n_fft) / hop;
    const spec = try allocator.alloc(Complex(T), frames * bins);
    defer allocator.free(spec);
    const output = try allocator.alloc(T, input_len);
    defer allocator.free(output);

    try expect(try stftWithOptions(T, allocator, input, &win, n_fft, hop, spec, .{ .center = true }) == frames);
    const used = try istftWithOptions(T, allocator, spec, &win, n_fft, hop, output, .{ .center = true });
    try expect(used == input_len);
    for (0..input_len) |i| try expectApproxEqAbs(input[i], output[i], tolerance);
}

test "centered STFT/ISTFT f64" {
    try testStftCenteredGeneric(f64);
}
test "centered STFT/ISTFT f32" {
    try testStftCenteredGeneric(f32);
}

fn testStftRoundTripGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);
    const n_fft: usize = 256;
    const hop: usize = 64;
    const input_len: usize = 1024;

    const input = try allocator.alloc(T, input_len);
    defer allocator.free(input);
    for (0..input_len) |i| {
        const t = @as(T, @floatFromInt(i)) / @as(T, @floatFromInt(input_len));
        input[i] = @sin(2.0 * std.math.pi * @as(T, 7.0) * t) +
            @as(T, 0.3) * @cos(2.0 * std.math.pi * @as(T, 23.0) * t);
    }

    var win: [n_fft]T = undefined;
    window(T, .hamming, &win);

    const bins = n_fft / 2 + 1;
    const frames = 1 + (input_len - n_fft) / hop;
    const spec = try allocator.alloc(Complex(T), frames * bins);
    defer allocator.free(spec);
    const output = try allocator.alloc(T, input_len);
    defer allocator.free(output);

    try expect(try stft(T, allocator, input, &win, n_fft, hop, spec) == frames);
    const used = try istft(T, allocator, spec, &win, n_fft, hop, output);
    try expect(used == input_len);

    for (0..input_len) |i| {
        try expectApproxEqAbs(input[i], output[i], tolerance);
    }
}

test "STFT/ISTFT round trip f64" {
    try testStftRoundTripGeneric(f64);
}
test "STFT/ISTFT round trip f32" {
    try testStftRoundTripGeneric(f32);
}

fn testBatchSimdIntegration(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const n: usize = 64;
    const blocks: usize = 5;
    const data = try allocator.alloc(Complex(T), n * blocks);
    defer allocator.free(data);
    const output = try allocator.alloc(Complex(T), n * blocks);
    defer allocator.free(output);

    var prng = std.Random.DefaultPrng.init(0x51D3);
    const random = prng.random();
    for (data) |*v| {
        v.* = .{
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
    }
    @memcpy(output, data);

    try expect(try fftBatch(T, allocator, output, n) == blocks);
    try expect(try ifftBatch(T, allocator, output, n) == blocks);

    const scale: T = (if (T == f32) 1e-4 else 1e-10) * @as(T, @floatFromInt(n));
    for (0..n * blocks) |i| {
        try expectApproxEqAbs(data[i].re, output[i].re, scale);
        try expectApproxEqAbs(data[i].im, output[i].im, scale);
    }
}

test "fftBatch SIMD path f64" {
    try testBatchSimdIntegration(f64);
}
test "fftBatch SIMD path f32" {
    try testBatchSimdIntegration(f32);
}

fn testBatchGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-5) else @as(T, 1e-11);
    const n: usize = 64;
    const count: usize = 3;

    const data = try allocator.alloc(Complex(T), n * count);
    defer allocator.free(data);
    const reference = try allocator.alloc(Complex(T), n * count);
    defer allocator.free(reference);
    const original = try allocator.alloc(Complex(T), n * count);
    defer allocator.free(original);

    var prng = std.Random.DefaultPrng.init(0xBA7C);
    const random = prng.random();
    for (data) |*v| {
        v.* = .{
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
    }
    @memcpy(reference, data);
    @memcpy(original, data);

    try expect(try fftBatch(T, allocator, data, n) == count);
    for (0..count) |i| {
        try fft_inplace.fftInPlace(T, allocator, reference[i * n .. (i + 1) * n]);
        const scale = tolerance * @as(T, @floatFromInt(n));
        for (0..n) |k| {
            try expectApproxEqAbs(reference[i * n + k].re, data[i * n + k].re, scale);
            try expectApproxEqAbs(reference[i * n + k].im, data[i * n + k].im, scale);
        }
    }

    try expect(try ifftBatch(T, allocator, data, n) == count);
    const scale = tolerance * @as(T, @floatFromInt(n));
    for (0..n * count) |i| {
        try expectApproxEqAbs(original[i].re, data[i].re, scale);
        try expectApproxEqAbs(original[i].im, data[i].im, scale);
    }
}

test "fftBatch/ifftBatch f64" {
    try testBatchGeneric(f64);
}
test "fftBatch/ifftBatch f32" {
    try testBatchGeneric(f32);
}

test "Blackman-Harris and Kaiser windows" {
    var bh: [9]f64 = undefined;
    window(f64, .blackman_harris, &bh);
    try expectApproxEqAbs(bh[0], 0.00006, 1e-9);
    try expectApproxEqAbs(bh[4], 1.0, 1e-9);
    try expectApproxEqAbs(bh[0], bh[8], 1e-12);

    var kaiser: [9]f64 = undefined;
    kaiserWindow(f64, &kaiser, 8.6);
    try expectApproxEqAbs(kaiser[4], 1.0, 1e-12);
    try expectApproxEqAbs(kaiser[0], kaiser[8], 1e-12);
    try expect(kaiser[0] < kaiser[1]);
}

fn testBatchRealGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);
    const n: usize = 64;
    const blocks: usize = 3;
    const bins = n / 2 + 1;

    const input = try allocator.alloc(T, n * blocks);
    defer allocator.free(input);
    var prng = std.Random.DefaultPrng.init(0x5EED);
    const random = prng.random();
    for (input) |*v| v.* = @floatCast(random.float(f64) * 2.0 - 1.0);

    const spec = try allocator.alloc(Complex(T), blocks * bins);
    defer allocator.free(spec);
    const output = try allocator.alloc(T, n * blocks);
    defer allocator.free(output);

    try expect(try fftBatchReal(T, allocator, input, spec, n) == blocks);
    try expect(try ifftBatchReal(T, allocator, spec, output, n) == blocks);

    const scale = tolerance * @as(T, @floatFromInt(n));
    for (0..blocks * n) |i| try expectApproxEqAbs(input[i], output[i], scale);
}

test "batch real FFT f64" {
    try testBatchRealGeneric(f64);
}
test "batch real FFT f32" {
    try testBatchRealGeneric(f32);
}
