//! 非 2/4 幂路径：2/3/5/7 混合基、Bluestein，以及 Bluestein 内部使用的原地逆变换。

const std = @import("std");
const math = std.math;
const fft_radix2 = @import("fft_radix2.zig");
const fft_base = @import("base.zig");

const Complex = std.math.Complex;
const Error = error{ InvalidSize, OutOfMemory };

const MAX_FACTOR = 7;

fn smallestFactor(n: usize) usize {
    for ([_]usize{ 2, 3, 5, 7 }) |p| {
        if (n % p == 0) return p;
    }
    return 0;
}

fn naiveStridedDft(comptime T: type, data: []const Complex(T), offset: usize, stride: usize, n: usize, out: []Complex(T)) void {
    for (0..n) |k| {
        var re: T = 0.0;
        var im: T = 0.0;
        for (0..n) |i| {
            const angle = -2.0 * math.pi * @as(f64, @floatFromInt(k)) * @as(f64, @floatFromInt(i)) / @as(f64, @floatFromInt(n));
            const c: T = @floatCast(@cos(angle));
            const s: T = @floatCast(@sin(angle));
            const v = data[offset + i * stride];
            re += v.re * c - v.im * s;
            im += v.re * s + v.im * c;
        }
        out[k] = Complex(T){ .re = re, .im = im };
    }
}

/// 混合基 DIT：把 n = r*m 拆成 r 个 m 点子变换，再做 r 点组合。
/// 只对 2/3/5/7 因子递归；其余情况回退 Bluestein（n>32）或朴素 DFT。
fn mixedDftRec(
    comptime T: type,
    allocator: std.mem.Allocator,
    data: []const Complex(T),
    offset: usize,
    stride: usize,
    n: usize,
    out: []Complex(T),
) Error!void {
    if (n == 1) {
        out[0] = data[offset];
        return;
    }

    const r = smallestFactor(n);
    if (r == 0) {
        if (n <= 32) {
            naiveStridedDft(T, data, offset, stride, n, out);
            return;
        }
        // 余下部分没有 2/3/5/7 因子：复制成连续缓冲区，走 Bluestein。
        const temp = try allocator.alloc(Complex(T), n);
        defer allocator.free(temp);
        for (0..n) |i| temp[i] = data[offset + i * stride];
        try fftBluestein(T, allocator, temp);
        @memcpy(out[0..n], temp);
        return;
    }

    const m = n / r;
    for (0..r) |j| {
        try mixedDftRec(T, allocator, data, offset + j * stride, stride * r, m, out[j * m .. (j + 1) * m]);
    }

    var roots: [MAX_FACTOR][MAX_FACTOR]Complex(T) = undefined;
    for (0..r) |q| {
        for (0..r) |j| {
            const angle = -2.0 * math.pi * @as(f64, @floatFromInt(q * j)) / @as(f64, @floatFromInt(r));
            roots[q][j] = Complex(T){
                .re = @floatCast(@cos(angle)),
                .im = @floatCast(@sin(angle)),
            };
        }
    }

    // W_n^{j*k1} 用 f64 递推，每 512 步精确重置。
    const step_angle: f64 = -2.0 * math.pi / @as(f64, @floatFromInt(n));
    const step_re = @cos(step_angle);
    const step_im = @sin(step_angle);
    var base_re: f64 = 1.0;
    var base_im: f64 = 0.0;

    var z: [MAX_FACTOR]Complex(T) = undefined;
    for (0..m) |k1| {
        if (k1 != 0 and k1 % 512 == 0) {
            const angle: f64 = -2.0 * math.pi * @as(f64, @floatFromInt(k1)) / @as(f64, @floatFromInt(n));
            base_re = @cos(angle);
            base_im = @sin(angle);
        }

        var w_re: f64 = 1.0;
        var w_im: f64 = 0.0;
        for (0..r) |j| {
            const y = out[j * m + k1];
            const wr: T = @floatCast(w_re);
            const wi: T = @floatCast(w_im);
            z[j] = Complex(T){
                .re = y.re * wr - y.im * wi,
                .im = y.re * wi + y.im * wr,
            };
            const next_re = w_re * base_re - w_im * base_im;
            const next_im = w_re * base_im + w_im * base_re;
            w_re = next_re;
            w_im = next_im;
        }

        for (0..r) |q| {
            var re: T = 0.0;
            var im: T = 0.0;
            for (0..r) |j| {
                const v = z[j];
                const w = roots[q][j];
                re += v.re * w.re - v.im * w.im;
                im += v.re * w.im + v.im * w.re;
            }
            out[k1 + m * q] = Complex(T){ .re = re, .im = im };
        }

        const next_re = base_re * step_re - base_im * step_im;
        const next_im = base_re * step_im + base_im * step_re;
        base_re = next_re;
        base_im = next_im;
    }
}

pub fn fftMixedRadix(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (n <= 1) return;
    if (isPowerOfTwo(n)) {
        return fft_radix2.fftRadix2(T, data);
    }
    if (n <= 32) {
        try optimizedDFTInPlace(T, allocator, data);
        return;
    }

    if (smallestFactor(n) != 0) {
        const out = try allocator.alloc(Complex(T), n);
        defer allocator.free(out);
        try mixedDftRec(T, allocator, data, 0, 1, n, out);
        @memcpy(data, out);
    } else {
        try fftBluestein(T, allocator, data);
    }
}

/// Bluestein 卷积所需的 chirp 因子 exp(-i*pi*k^2/n)。
///
/// k^2 先对 2n 取模，再用 f64 计算相位，避免大 k 时 f32 的
/// 尾数截断和三角函数参数约简误差。
fn bluesteinChirp(comptime T: type, k: usize, n: usize) Complex(T) {
    const kk: u128 = @as(u128, k) * @as(u128, k);
    const period: u128 = @as(u128, n) * 2;
    const reduced: u128 = kk % period;
    const phase: f64 = math.pi * @as(f64, @floatFromInt(reduced)) / @as(f64, @floatFromInt(n));
    return Complex(T){
        .re = @floatCast(@cos(phase)),
        .im = @floatCast(-@sin(phase)),
    };
}

fn zero(comptime T: type) Complex(T) {
    return Complex(T){ .re = @as(T, 0.0), .im = @as(T, 0.0) };
}

/// m 必须是 2 的幂；用于 Bluestein 的卷积结果还原。
fn ifftPow2InPlace(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (n == 0) return;
    for (data) |*v| v.im = -v.im;
    try fft_base.fftInPlaceBase(T, allocator, data);
    const inv = @as(T, 1.0) / @as(T, @floatFromInt(n));
    for (data) |*v| {
        v.re *= inv;
        v.im = -v.im * inv;
    }
}

pub fn fftBluestein(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (n <= 1) return;
    const m = nextPowerOfTwo(2 * n - 1);

    const chirp = try allocator.alloc(Complex(T), n);
    defer allocator.free(chirp);
    for (0..n) |k| chirp[k] = bluesteinChirp(T, k, n);

    const a = try allocator.alloc(Complex(T), m);
    defer allocator.free(a);
    const b = try allocator.alloc(Complex(T), m);
    defer allocator.free(b);
    const c = try allocator.alloc(Complex(T), m);
    defer allocator.free(c);

    for (0..n) |k| a[k] = data[k].mul(chirp[k]);
    for (n..m) |k| a[k] = zero(T);

    for (0..n) |k| b[k] = Complex(T){ .re = chirp[k].re, .im = -chirp[k].im };
    for (1..n) |k| b[m - k] = b[k];
    for (n..(m - n + 1)) |k| b[k] = zero(T);

    try fft_base.fftInPlaceBase(T, allocator, a);
    try fft_base.fftInPlaceBase(T, allocator, b);
    for (0..m) |k| c[k] = a[k].mul(b[k]);
    try ifftPow2InPlace(T, allocator, c);
    for (0..n) |k| data[k] = c[k].mul(chirp[k]);
}

pub fn optimizedDFTInPlace(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (n <= 1) return;
    const temp = try allocator.alloc(Complex(T), n);
    defer allocator.free(temp);
    const twiddle = try allocator.alloc(Complex(T), n);
    defer allocator.free(twiddle);

    for (0..n) |j| {
        const angle = -2.0 * math.pi * @as(T, @floatFromInt(j)) / @as(T, @floatFromInt(n));
        twiddle[j] = Complex(T){
            .re = math.cos(angle),
            .im = math.sin(angle),
        };
    }
    for (0..n) |k| {
        temp[k] = zero(T);
        for (0..n) |j| {
            const twiddle_idx = (k * j) % n;
            const product = Complex(T){
                .re = data[j].re * twiddle[twiddle_idx].re - data[j].im * twiddle[twiddle_idx].im,
                .im = data[j].re * twiddle[twiddle_idx].im + data[j].im * twiddle[twiddle_idx].re,
            };
            temp[k] = Complex(T){
                .re = temp[k].re + product.re,
                .im = temp[k].im + product.im,
            };
        }
    }
    @memcpy(data, temp);
}

fn isPowerOfTwo(n: usize) bool {
    return n > 0 and (n & (n - 1)) == 0;
}

fn nextPowerOfTwo(n: usize) usize {
    if (isPowerOfTwo(n)) return n;
    var power: usize = 1;
    while (power < n) power <<= 1;
    return power;
}

const expectApproxEqRel = std.testing.expectApproxEqRel;
const expectApproxEqAbs = std.testing.expectApproxEqAbs;
const expect = std.testing.expect;

fn testMixedRadixGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-5) else @as(T, 1e-10);

    // 8-point FFT vs DFT
    const test_data = [_]T{ @as(T, 1.0), @as(T, 2.0), @as(T, 1.0), @as(T, -1.0), @as(T, 1.5), @as(T, 0.5), @as(T, -0.5), @as(T, 2.5) };
    const fft_data = try allocator.alloc(Complex(T), 8);
    defer allocator.free(fft_data);
    for (0..8) |i| {
        fft_data[i] = Complex(T){ .re = test_data[i], .im = @as(T, 0.0) };
    }
    try fftMixedRadix(T, allocator, fft_data);

    const dft_data = try allocator.alloc(Complex(T), 8);
    defer allocator.free(dft_data);
    for (0..8) |k| {
        dft_data[k] = zero(T);
        for (0..8) |n| {
            const angle = -2.0 * math.pi * @as(T, @floatFromInt(k * n)) / @as(T, 8.0);
            const w = Complex(T){ .re = @cos(angle), .im = @sin(angle) };
            const input_val = Complex(T){ .re = test_data[n], .im = @as(T, 0.0) };
            dft_data[k] = Complex(T){
                .re = dft_data[k].re + input_val.re * w.re - input_val.im * w.im,
                .im = dft_data[k].im + input_val.re * w.im + input_val.im * w.re,
            };
        }
    }
    for (0..8) |i| {
        try expectApproxEqRel(fft_data[i].re, dft_data[i].re, tolerance);
        try expectApproxEqAbs(fft_data[i].im, dft_data[i].im, tolerance);
    }

    // Non-power-of-2 mixed radix: only DC is checked here.
    {
        const size = 15; // 3 * 5
        const input = try allocator.alloc(Complex(T), size);
        defer allocator.free(input);
        for (0..size) |i| {
            input[i] = Complex(T){ .re = @as(T, @floatFromInt(i)), .im = @as(T, 0.0) };
        }
        try fftMixedRadix(T, allocator, input);
        const expected_dc = @as(T, @floatFromInt((size - 1) * size / 2));
        try expectApproxEqRel(expected_dc, input[0].re, tolerance);
    }
}

test "Mixed radix and DFT correctness f32" {
    try testMixedRadixGeneric(f32);
}
test "Mixed radix and DFT correctness f64" {
    try testMixedRadixGeneric(f64);
}

/// 混合基/Bluestein 路径与直接 DFT 的完整频谱对比。
fn testBluesteinSpectrumGeneric(comptime T: type, n: usize) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-3) else @as(T, 1e-9);

    const fft_data = try allocator.alloc(Complex(T), n);
    defer allocator.free(fft_data);
    const twiddle = try allocator.alloc(Complex(T), n);
    defer allocator.free(twiddle);
    var prng = std.Random.DefaultPrng.init(2026);
    const random = prng.random();
    for (0..n) |i| {
        fft_data[i] = Complex(T){
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
        const angle = -2.0 * math.pi * @as(f64, @floatFromInt(i)) / @as(f64, @floatFromInt(n));
        twiddle[i] = Complex(T){
            .re = @floatCast(@cos(angle)),
            .im = @floatCast(@sin(angle)),
        };
    }
    const reference = try allocator.dupe(Complex(T), fft_data);
    defer allocator.free(reference);

    try fftMixedRadix(T, allocator, fft_data);
    for (0..n) |k| {
        var re: f64 = 0.0;
        var im: f64 = 0.0;
        for (0..n) |j| {
            const w = twiddle[(k * j) % n];
            re += @as(f64, reference[j].re) * @as(f64, w.re) - @as(f64, reference[j].im) * @as(f64, w.im);
            im += @as(f64, reference[j].re) * @as(f64, w.im) + @as(f64, reference[j].im) * @as(f64, w.re);
        }
        const scale = @as(f64, tolerance) * @as(f64, @floatFromInt(n));
        try expectApproxEqAbs(re, @as(f64, fft_data[k].re), scale);
        try expectApproxEqAbs(im, @as(f64, fft_data[k].im), scale);
    }
}

test "Mixed/Bluestein full spectrum f32" {
    try testBluesteinSpectrumGeneric(f32, 100);
    try testBluesteinSpectrumGeneric(f32, 1000);
    try testBluesteinSpectrumGeneric(f32, 1200);
}
test "Mixed/Bluestein full spectrum f64" {
    try testBluesteinSpectrumGeneric(f64, 33);
    try testBluesteinSpectrumGeneric(f64, 100);
    try testBluesteinSpectrumGeneric(f64, 1000);
    try testBluesteinSpectrumGeneric(f64, 1200);
    try testBluesteinSpectrumGeneric(f64, 4410);
}

/// 大素数长度上，f32 Bluestein 的相位精度回归。
fn testBluesteinF32Tone() !void {
    const allocator = std.testing.allocator;
    const n: usize = 65537;
    const k0: usize = n / 4;
    const x = try allocator.alloc(Complex(f32), n);
    defer allocator.free(x);

    for (0..n) |i| {
        const phase: f64 = 2.0 * math.pi * @as(f64, @floatFromInt(k0)) *
            @as(f64, @floatFromInt(i)) / @as(f64, @floatFromInt(n));
        x[i] = Complex(f32){
            .re = @floatCast(@cos(phase)),
            .im = @floatCast(@sin(phase)),
        };
    }

    try fftMixedRadix(f32, allocator, x);

    var peak: f32 = 0.0;
    var leak: f32 = 0.0;
    for (0..n) |k| {
        const mag = @sqrt(x[k].re * x[k].re + x[k].im * x[k].im);
        if (k == k0) {
            peak = mag;
        } else if (mag > leak) {
            leak = mag;
        }
    }

    const n_f32: f32 = @floatFromInt(n);
    try expect(@abs(peak - n_f32) < 1e-3 * n_f32);
    try expect(leak / n_f32 < 1e-5);
}

test "Bluestein f32 phase accuracy" {
    try testBluesteinF32Tone();
}

fn testMixedRadixEdgeGeneric(comptime T: type) !void {
    const tolerance: T = if (T == f32) @as(T, 1e-6) else @as(T, 1e-12);
    var empty: [0]Complex(T) = undefined;
    try fftMixedRadix(T, std.testing.allocator, empty[0..]);

    var one = [_]Complex(T){Complex(T){ .re = @as(T, 7.0), .im = @as(T, 0.0) }};
    try fftMixedRadix(T, std.testing.allocator, one[0..]);
    try expectApproxEqRel(one[0].re, @as(T, 7.0), tolerance);

    var not_pow2 = [_]Complex(T){ Complex(T){ .re = @as(T, 1.0), .im = @as(T, 0.0) }, Complex(T){ .re = @as(T, 2.0), .im = @as(T, 0.0) }, Complex(T){ .re = @as(T, 3.0), .im = @as(T, 0.0) } };
    try fftMixedRadix(T, std.testing.allocator, not_pow2[0..]);
}

test "Mixed radix edge cases f32" {
    try testMixedRadixEdgeGeneric(f32);
}
test "Mixed radix edge cases f64" {
    try testMixedRadixEdgeGeneric(f64);
}
