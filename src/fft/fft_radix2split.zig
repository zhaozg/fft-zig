//! 2·4^k 长度的 FFT：DIT 拆成两个 N/2 点 Radix-4 FFT，再做 O(N) 合并。
//!
//! 512、2048、8192… 这类长度既不是 4 的幂，直接走 Radix-2 会比
//! Radix-4 慢 1.5–1.8 倍；拆半后两个子变换都能用 Radix-4。

const std = @import("std");
const math = std.math;
const fft_utils = @import("utils.zig");
const fft_radix4 = @import("fft_radix4.zig");

const Complex = std.math.Complex;
const isPowerOfTwo = fft_utils.isPowerOfTwo;
const isPowerOfFour = fft_utils.isPowerOfFour;

pub const THRESHOLD = 512;
pub const Error = error{ InvalidSize, OutOfMemory };

pub fn fftSplitInPlace(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (n <= 1) return;
    if (!isPowerOfTwo(n) or isPowerOfFour(n)) return error.InvalidSize;

    const m = n / 2;
    if (!isPowerOfFour(m)) return error.InvalidSize;

    const even = try allocator.alloc(Complex(T), m);
    defer allocator.free(even);
    const odd = try allocator.alloc(Complex(T), m);
    defer allocator.free(odd);

    for (0..m) |k| {
        even[k] = data[2 * k];
        odd[k] = data[2 * k + 1];
    }

    try fft_radix4.fftRadix4InPlace(T, allocator, even);
    try fft_radix4.fftRadix4InPlace(T, allocator, odd);

    // W_N^k 用 f64 递推，每 512 步精确重置。
    const step_angle: f64 = -2.0 * math.pi / @as(f64, @floatFromInt(n));
    const step_re = @cos(step_angle);
    const step_im = @sin(step_angle);
    var w_re: f64 = 1.0;
    var w_im: f64 = 0.0;

    for (0..m) |k| {
        if (k != 0 and k % 512 == 0) {
            const angle: f64 = -2.0 * math.pi * @as(f64, @floatFromInt(k)) / @as(f64, @floatFromInt(n));
            w_re = @cos(angle);
            w_im = @sin(angle);
        }

        const wr: T = @floatCast(w_re);
        const wi: T = @floatCast(w_im);
        const t_re = wr * odd[k].re - wi * odd[k].im;
        const t_im = wr * odd[k].im + wi * odd[k].re;

        data[k] = Complex(T){ .re = even[k].re + t_re, .im = even[k].im + t_im };
        data[k + m] = Complex(T){ .re = even[k].re - t_re, .im = even[k].im - t_im };

        const next_re = w_re * step_re - w_im * step_im;
        const next_im = w_re * step_im + w_im * step_re;
        w_re = next_re;
        w_im = next_im;
    }
}

const expectApproxEqAbs = std.testing.expectApproxEqAbs;

fn testSplitVsDftGeneric(comptime T: type, n: usize) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);

    const data = try allocator.alloc(Complex(T), n);
    defer allocator.free(data);
    const reference = try allocator.alloc(Complex(T), n);
    defer allocator.free(reference);

    var prng = std.Random.DefaultPrng.init(0xA11CE + n);
    const random = prng.random();
    for (0..n) |i| {
        const value = Complex(T){
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
        data[i] = value;
        reference[i] = value;
    }

    try fftSplitInPlace(T, allocator, data);

    for (0..n) |k| {
        var expected_re: T = 0.0;
        var expected_im: T = 0.0;
        for (0..n) |j| {
            const angle = -2.0 * math.pi * @as(T, @floatFromInt(k)) * @as(T, @floatFromInt(j)) / @as(T, @floatFromInt(n));
            const c = math.cos(angle);
            const s = math.sin(angle);
            expected_re += reference[j].re * c - reference[j].im * s;
            expected_im += reference[j].re * s + reference[j].im * c;
        }
        const scale = tolerance * @as(T, @floatFromInt(n));
        try expectApproxEqAbs(expected_re, data[k].re, scale);
        try expectApproxEqAbs(expected_im, data[k].im, scale);
    }
}

test "Split 2*4^k FFT matches DFT f32 n=512" {
    try testSplitVsDftGeneric(f32, 512);
}

test "Split 2*4^k FFT matches DFT f64 n=512" {
    try testSplitVsDftGeneric(f64, 512);
}

test "Split 2*4^k FFT matches DFT f64 n=2048" {
    try testSplitVsDftGeneric(f64, 2048);
}

test "Split rejects 4^k sizes" {
    var data = [_]Complex(f64){
        .{ .re = 1.0, .im = 0.0 },
        .{ .re = 2.0, .im = 0.0 },
        .{ .re = 3.0, .im = 0.0 },
        .{ .re = 4.0, .im = 0.0 },
    };
    try std.testing.expectError(error.InvalidSize, fftSplitInPlace(f64, std.testing.allocator, &data));
}
