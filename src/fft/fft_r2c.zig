//! 实数到复数 FFT。
//!
//! 偶数长度用 N/2 点复数 FFT 打包计算（实部放偶数样本，虚部放奇数样本），
//! 再做一次 O(N) 的频谱解缠；奇数长度回退到 N 点复数 FFT。

const std = @import("std");
const math = std.math;

const fftInPlace = @import("fft_inplace.zig").fftInPlace;
const Complex = std.math.Complex;

pub const Error = error{ InvalidSize, BufferSizeMismatch, OutOfMemory };

/// 实数到复数 FFT。`output` 为交织的 re/im，至少 `2*(n/2+1)` 个 T；
/// `magnitude` 至少 `n/2+1`。只写前 `n/2+1` 个 bin，正向不归一化。
pub fn fftR2C(comptime T: type, allocator: std.mem.Allocator, input: []const T, output: []T, magnitude: []T) Error!void {
    const out_len = input.len / 2 + 1;
    if (output.len < 2 * out_len) return error.BufferSizeMismatch;
    if (magnitude.len < out_len) return error.BufferSizeMismatch;

    // output 是交织的 re/im；直接把它看成复数数组，省掉临时缓冲区。
    const raw = std.mem.sliceAsBytes(output[0 .. 2 * out_len]);
    const lower = std.mem.bytesAsSlice(Complex(T), raw);
    try fftR2CComplex(T, allocator, input, lower, magnitude);
}

/// 把 k=0..N/2 的谱线直接写进 `out`；`magnitude` 为 null 时不计算幅值。
pub fn fftR2CComplex(comptime T: type, allocator: std.mem.Allocator, input: []const T, out: []Complex(T), magnitude: ?[]T) Error!void {
    const out_len = input.len / 2 + 1;
    if (out.len < out_len) return error.BufferSizeMismatch;
    if (magnitude) |mag| {
        if (mag.len < out_len) return error.BufferSizeMismatch;
    }
    try fftR2CImpl(T, allocator, input, out, magnitude);
}

fn fftR2CImpl(comptime T: type, allocator: std.mem.Allocator, input: []const T, output: []Complex(T), magnitude: ?[]T) Error!void {
    const n = input.len;
    if (n == 0) {
        output[0] = Complex(T){ .re = @as(T, 0.0), .im = @as(T, 0.0) };
        if (magnitude) |mag| mag[0] = @as(T, 0.0);
        return;
    }
    if (n % 2 == 0) {
        try realFftEven(T, allocator, input, output, magnitude);
    } else {
        try fullComplexFft(T, allocator, input, output, magnitude);
    }
}

fn storeBin(comptime T: type, output: []Complex(T), magnitude: ?[]T, k: usize, value: Complex(T)) void {
    output[k] = value;
    if (magnitude) |mag| {
        mag[k] = @sqrt(value.re * value.re + value.im * value.im);
    }
}

fn fullComplexFft(comptime T: type, allocator: std.mem.Allocator, input: []const T, output: []Complex(T), magnitude: ?[]T) Error!void {
    const n = input.len;
    const out_len = n / 2 + 1;
    const buffer = try allocator.alloc(Complex(T), n);
    defer allocator.free(buffer);
    for (0..n) |i| {
        buffer[i] = Complex(T){ .re = input[i], .im = @as(T, 0.0) };
    }
    try fftInPlace(T, allocator, buffer);
    for (0..out_len) |k| storeBin(T, output, magnitude, k, buffer[k]);
}

/// 把 N/2 点打包 FFT 的 z 解缠成实数输入的 N/2+1 个谱线。
pub fn untangleEven(comptime T: type, z: []const Complex(T), output: []Complex(T)) void {
    const m = z.len;
    const n = 2 * m;
    std.debug.assert(output.len >= m + 1);

    const x0 = Complex(T){ .re = z[0].re + z[0].im, .im = @as(T, 0.0) };
    const xm = Complex(T){ .re = z[0].re - z[0].im, .im = @as(T, 0.0) };
    output[0] = x0;
    output[m] = xm;

    // W_N^k 用 f64 递推，每 512 步用一次精确三角函数重置，避免累积漂移。
    const step_angle: f64 = -2.0 * math.pi / @as(f64, @floatFromInt(n));
    const step_re = @cos(step_angle);
    const step_im = @sin(step_angle);
    var w_re: f64 = 1.0;
    var w_im: f64 = 0.0;

    for (1..m) |k| {
        const next_re = w_re * step_re - w_im * step_im;
        const next_im = w_re * step_im + w_im * step_re;
        w_re = next_re;
        w_im = next_im;
        if (k % 512 == 0) {
            const angle: f64 = -2.0 * math.pi * @as(f64, @floatFromInt(k)) / @as(f64, @floatFromInt(n));
            w_re = @cos(angle);
            w_im = @sin(angle);
        }

        const a = z[k];
        const b = z[m - k];

        // E = (Z[k] + conj(Z[m-k])) / 2
        const e_re = (a.re + b.re) * @as(T, 0.5);
        const e_im = (a.im - b.im) * @as(T, 0.5);

        // D = (Z[k] - conj(Z[m-k])) / 2，O = D / i = (D.im, -D.re)
        const d_re = (a.re - b.re) * @as(T, 0.5);
        const d_im = (a.im + b.im) * @as(T, 0.5);
        const o_re = d_im;
        const o_im = -d_re;

        const wr: T = @floatCast(w_re);
        const wi: T = @floatCast(w_im);

        // W * O
        const wo_re = wr * o_re - wi * o_im;
        const wo_im = wr * o_im + wi * o_re;

        output[k] = Complex(T){
            .re = e_re + wo_re,
            .im = e_im + wo_im,
        };
    }
}

fn storeSpectrum(comptime T: type, comptime power: bool, out: []T, k: usize, re: T, im: T) void {
    const p = re * re + im * im;
    out[k] = if (power) p else @sqrt(p);
}

/// 解缠并直接写幅度/功率谱，使用预先算好的 W_N^k 表。
pub fn untangleEvenSpectrumTw(comptime T: type, comptime power: bool, z: []const Complex(T), tw: []const Complex(T), out: []T) void {
    const m = z.len;
    std.debug.assert(out.len >= m + 1);
    std.debug.assert(tw.len >= m);

    storeSpectrum(T, power, out, 0, z[0].re + z[0].im, 0);
    storeSpectrum(T, power, out, m, z[0].re - z[0].im, 0);

    for (1..m) |k| {
        const a = z[k];
        const b = z[m - k];
        const e_re = (a.re + b.re) * @as(T, 0.5);
        const e_im = (a.im - b.im) * @as(T, 0.5);
        const d_re = (a.re - b.re) * @as(T, 0.5);
        const d_im = (a.im + b.im) * @as(T, 0.5);
        const o_re = d_im;
        const o_im = -d_re;
        const w = tw[k];
        const wo_re = w.re * o_re - w.im * o_im;
        const wo_im = w.re * o_im + w.im * o_re;
        storeSpectrum(T, power, out, k, e_re + wo_re, e_im + wo_im);
    }
}

fn realFftEven(comptime T: type, allocator: std.mem.Allocator, input: []const T, output: []Complex(T), magnitude: ?[]T) Error!void {
    const n = input.len;
    const m = n / 2;
    const z = try allocator.alloc(Complex(T), m);
    defer allocator.free(z);

    for (0..m) |k| {
        z[k] = Complex(T){ .re = input[2 * k], .im = input[2 * k + 1] };
    }
    try fftInPlace(T, allocator, z);
    untangleEven(T, z, output);

    if (magnitude) |mag| {
        for (0..m + 1) |k| {
            mag[k] = @sqrt(output[k].re * output[k].re + output[k].im * output[k].im);
        }
    }
}

const expect = std.testing.expect;
const expectApproxEqAbs = std.testing.expectApproxEqAbs;

fn testR2CGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;

    const size = 128;
    const input = try allocator.alloc(T, size);
    defer allocator.free(input);

    for (0..size) |i| {
        const t = @as(T, @floatFromInt(i)) / @as(T, @floatFromInt(size));
        input[i] = @sin(2.0 * std.math.pi * @as(T, 5.0) * t) + @as(T, 0.5) * @cos(2.0 * std.math.pi * @as(T, 10.0) * t);
    }

    const out_len = size / 2 + 1;
    const output = try allocator.alloc(T, 2 * out_len);
    defer allocator.free(output);
    const magnitude = try allocator.alloc(T, out_len);
    defer allocator.free(magnitude);

    try fftR2C(T, allocator, input, output, magnitude);
    try expect(magnitude[5] > @as(T, 0.0));
    try expect(magnitude[10] > @as(T, 0.0));
}

test "Real-to-complex FFT f32" {
    try testR2CGeneric(f32);
}
test "Real-to-complex FFT f64" {
    try testR2CGeneric(f64);
}

/// 偶数长度走打包路径，结果应与 N 点复数 FFT 的前 N/2+1 个 bin 一致。
fn testR2CPackedMatchesComplexGeneric(comptime T: type, n: usize) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-6) else @as(T, 1e-10);
    const out_len = n / 2 + 1;

    const input = try allocator.alloc(T, n);
    defer allocator.free(input);
    const output = try allocator.alloc(T, 2 * out_len);
    defer allocator.free(output);
    const magnitude = try allocator.alloc(T, out_len);
    defer allocator.free(magnitude);
    const complex = try allocator.alloc(Complex(T), n);
    defer allocator.free(complex);

    var prng = std.Random.DefaultPrng.init(11);
    const random = prng.random();
    for (0..n) |i| {
        input[i] = @floatCast(random.float(f64) * 2.0 - 1.0);
        complex[i] = Complex(T){ .re = input[i], .im = @as(T, 0.0) };
    }

    try fftR2C(T, allocator, input, output, magnitude);
    try fftInPlace(T, allocator, complex);

    for (0..out_len) |k| {
        const scale = @as(T, @floatFromInt(n));
        try expectApproxEqAbs(complex[k].re, output[2 * k], tolerance * scale);
        try expectApproxEqAbs(complex[k].im, output[2 * k + 1], tolerance * scale);
        try expectApproxEqAbs(@sqrt(complex[k].re * complex[k].re + complex[k].im * complex[k].im), magnitude[k], tolerance * scale);
    }
}

test "R2C packed path matches complex FFT n=64" {
    try testR2CPackedMatchesComplexGeneric(f64, 64);
}
test "R2C packed path matches complex FFT n=128 f32" {
    try testR2CPackedMatchesComplexGeneric(f32, 128);
}
test "R2C packed path matches complex FFT n=1000" {
    try testR2CPackedMatchesComplexGeneric(f64, 1000);
}
test "R2C odd length matches complex FFT n=65" {
    try testR2CPackedMatchesComplexGeneric(f64, 65);
}

fn testR2CSineGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-5) else @as(T, 1e-10);
    const N: usize = 64;
    const f: T = @as(T, 1.0);
    const input = try allocator.alloc(T, N);
    defer allocator.free(input);
    for (0..N) |i| {
        input[i] = @sin(2.0 * std.math.pi * f * @as(T, @floatFromInt(i)) / @as(T, @floatFromInt(N)));
    }
    const out_len = N / 2 + 1;
    const output = try allocator.alloc(T, 2 * out_len);
    defer allocator.free(output);
    const magnitude = try allocator.alloc(T, out_len);
    defer allocator.free(magnitude);
    try fftR2C(T, allocator, input, output, magnitude);
    try expectApproxEqAbs(magnitude[1], @as(T, @floatFromInt(N)) / @as(T, 2.0), tolerance * N);
}

test "fftR2C 单一正弦波 f32" {
    try testR2CSineGeneric(f32);
}
test "fftR2C 单一正弦波 f64" {
    try testR2CSineGeneric(f64);
}

fn testR2CDcGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-5) else @as(T, 1e-10);
    const N: usize = 32;
    const input = try allocator.alloc(T, N);
    defer allocator.free(input);
    for (0..N) |i| {
        input[i] = @as(T, 3.0);
    }
    const out_len = N / 2 + 1;
    const output = try allocator.alloc(T, 2 * out_len);
    defer allocator.free(output);
    const magnitude = try allocator.alloc(T, out_len);
    defer allocator.free(magnitude);
    try fftR2C(T, allocator, input, output, magnitude);
    try expectApproxEqAbs(output[0], @as(T, @floatFromInt(N)) * @as(T, 3.0), tolerance * N);
    try expectApproxEqAbs(output[1], @as(T, 0.0), tolerance * N);
}

test "fftR2C 直流分量 f32" {
    try testR2CDcGeneric(f32);
}
test "fftR2C 直流分量 f64" {
    try testR2CDcGeneric(f64);
}

fn testR2CZeroGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-6) else @as(T, 1e-12);
    const N: usize = 20;
    const input = try allocator.alloc(T, N);
    defer allocator.free(input);
    for (0..N) |i| {
        input[i] = @as(T, 0.0);
    }
    const out_len = N / 2 + 1;
    const output = try allocator.alloc(T, 2 * out_len);
    defer allocator.free(output);
    const magnitude = try allocator.alloc(T, out_len);
    defer allocator.free(magnitude);
    try fftR2C(T, allocator, input, output, magnitude);
    for (0..2 * out_len) |i| {
        try expectApproxEqAbs(output[i], @as(T, 0.0), tolerance);
    }
}

test "fftR2C 全零输入 f32" {
    try testR2CZeroGeneric(f32);
}
test "fftR2C 全零输入 f64" {
    try testR2CZeroGeneric(f64);
}

fn testR2CEdgeGeneric(comptime T: type) !void {
    const tolerance: T = if (T == f32) @as(T, 1e-6) else @as(T, 1e-12);
    var empty: [0]T = undefined;
    var out_empty: [2]T = undefined;
    var mag_empty: [1]T = undefined;
    try fftR2C(T, std.testing.allocator, empty[0..], out_empty[0..], mag_empty[0..]);
    try expect(out_empty[0] == @as(T, 0.0));
    try expect(out_empty[1] == @as(T, 0.0));

    var one = [_]T{@as(T, 7.0)};
    var out_one: [2]T = undefined;
    var mag_one: [1]T = undefined;
    try fftR2C(T, std.testing.allocator, one[0..], out_one[0..], mag_one[0..]);
    try expectApproxEqAbs(out_one[0], @as(T, 7.0), tolerance);
    try expectApproxEqAbs(out_one[1], @as(T, 0.0), tolerance);
    try expectApproxEqAbs(mag_one[0], @as(T, 7.0), tolerance);
}

test "R2C FFT edge cases f32" {
    try testR2CEdgeGeneric(f32);
}
test "R2C FFT edge cases f64" {
    try testR2CEdgeGeneric(f64);
}
