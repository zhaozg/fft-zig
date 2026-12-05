//! Generic FFT (Fast Fourier Transform) implementation in Zig.
//!
//! Features:
//! - f32/f64 via `comptime T`
//! - Radix-2 and radix-4 complex transforms with per-stage twiddle tables
//! - Real-input transforms using an N/2-point complex FFT
//! - Arbitrary lengths via 2/3/5/7 mixed radix, with Bluestein fallback
//! - In-place complex transform and matching inverse

const std = @import("std");
const math = std.math;
const fft_r2c = @import("fft/fft_r2c.zig");
const fft_inplace = @import("fft/fft_inplace.zig");
const fft_ifft = @import("fft/ifft.zig");
const fft_plan = @import("fft/plan.zig");
const fft_dsp = @import("fft/dsp.zig");
const fft_real_plan = @import("fft/real_plan.zig");

/// 本模块统一的错误集合。
pub const Error = error{ InvalidSize, BufferSizeMismatch, OutOfMemory };

// 向后兼容的类型别名
pub const Complex = std.math.Complex(f64);

pub const fftInPlace = fft_inplace.fftInPlace;
pub const ifftInPlace = fft_ifft.ifftInPlace;
pub const Plan = fft_plan.Plan;
pub const RealPlan = fft_real_plan.RealPlan;
pub const SpectrumMode = fft_real_plan.SpectrumMode;

// 2D、频谱搬移与窗函数
pub const fft2d = fft_dsp.fft2d;
pub const ifft2d = fft_dsp.ifft2d;
pub const rfft2d = fft_dsp.rfft2d;
pub const irfft2d = fft_dsp.irfft2d;
pub const fftShift = fft_dsp.fftShift;
pub const ifftShift = fft_dsp.ifftShift;
pub const fftShift2d = fft_dsp.fftShift2d;
pub const ifftShift2d = fft_dsp.ifftShift2d;
pub const Window = fft_dsp.Window;
pub const window = fft_dsp.window;
pub const stft = fft_dsp.stft;
pub const istft = fft_dsp.istft;
pub const stftWithOptions = fft_dsp.stftWithOptions;
pub const istftWithOptions = fft_dsp.istftWithOptions;
pub const StftOptions = fft_dsp.StftOptions;
pub const IstftOptions = fft_dsp.IstftOptions;
pub const fftBatch = fft_dsp.fftBatch;
pub const ifftBatch = fft_dsp.ifftBatch;
pub const fftBatchReal = fft_dsp.fftBatchReal;
pub const ifftBatchReal = fft_dsp.ifftBatchReal;

/// 实数到复数 FFT。
///
/// `output.len` 必须等于 `input.len`。返回完整的 N 点双边谱：
/// `output[0]` 是 DC，`output[N/2]` 是 Nyquist（偶数 N），
/// 其余上半谱由共轭对称补全，因此整个 `output` 都是有效数据。
///
/// 正向变换不做归一化。需要补零时，请先构造长度为 N 的输入缓冲区。
pub fn fft(comptime T: type, allocator: std.mem.Allocator, input: []const T, output: []std.math.Complex(T)) Error!void {
    const n = input.len;
    if (n == 0) {
        if (output.len != 0) return error.BufferSizeMismatch;
        return;
    }
    if (output.len != n) return error.BufferSizeMismatch;

    const half = n / 2;
    const spec_len = half + 1;

    // 偶数长度时 fftR2CComplex 内部用 N/2 点复数 FFT；结果直接写进 output 的下半谱。
    try fft_r2c.fftR2CComplex(T, allocator, input, output[0..spec_len], null);

    // Nyquist 是实数；避免复数舍入误差泄漏到虚部。
    if (n % 2 == 0) output[half].im = @as(T, 0.0);

    // 用共轭对称补全上半谱，保证整个 output 被初始化。
    for (1..spec_len) |k| {
        const mirror = n - k;
        if (mirror > half) {
            output[mirror] = std.math.Complex(T){ .re = output[k].re, .im = -output[k].im };
        }
    }
}

/// Direct DFT implementation for testing and verification
pub fn dft(comptime T: type, input: []const std.math.Complex(T), output: []std.math.Complex(T)) void {
    const n = input.len;
    std.debug.assert(output.len >= n);

    for (0..n) |k| {
        output[k] = std.math.Complex(T){ .re = @as(T, 0.0), .im = @as(T, 0.0) };

        for (0..n) |j| {
            const angle = -2.0 * math.pi * @as(T, @floatFromInt(k)) * @as(T, @floatFromInt(j)) / @as(T, @floatFromInt(n));
            const w = std.math.Complex(T){
                .re = math.cos(angle),
                .im = math.sin(angle),
            };

            output[k] = output[k].add(input[j].mul(w));
        }
    }
}

// 向后兼容的便捷别名
pub const fft_f64 = fft(f64);
pub const fft_f32 = fft(f32);
pub const fftInPlace_f64 = fftInPlace(f64);
pub const fftInPlace_f32 = fftInPlace(f32);
pub const ifftInPlace_f64 = ifftInPlace(f64);
pub const ifftInPlace_f32 = ifftInPlace(f32);

// 导出 fftR2C 供外部使用
pub const fftR2C = fft_r2c.fftR2C;

const expect = std.testing.expect;
const expectApproxEqAbs = std.testing.expectApproxEqAbs;

fn testFftContractGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const n: usize = 64;
    const tolerance: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);

    const input = try allocator.alloc(T, n);
    defer allocator.free(input);
    for (0..n) |i| {
        const t = @as(T, @floatFromInt(i)) / @as(T, @floatFromInt(n));
        input[i] = @sin(2.0 * std.math.pi * @as(T, 5.0) * t) +
            @as(T, 0.3) * @cos(2.0 * std.math.pi * @as(T, 11.0) * t);
    }

    // 用哨兵值预填，确保函数写满整个输出（这是一个栈缓冲区，不经过分配器）。
    var output: [n]std.math.Complex(T) = undefined;
    for (&output) |*v| v.* = .{ .re = @as(T, 1e30), .im = @as(T, -1e30) };

    try fft(T, allocator, input, &output);

    // 与直接 DFT 对比全部 N 个 bin。
    var reference: [n]std.math.Complex(T) = undefined;
    for (0..n) |i| reference[i] = .{ .re = input[i], .im = @as(T, 0.0) };
    var expected: [n]std.math.Complex(T) = undefined;
    dft(T, &reference, &expected);

    for (0..n) |k| {
        try expectApproxEqAbs(expected[k].re, output[k].re, tolerance * @as(T, @floatFromInt(n)));
        try expectApproxEqAbs(expected[k].im, output[k].im, tolerance * @as(T, @floatFromInt(n)));
    }

    // 实数输入的共轭对称性。
    for (1..n / 2) |k| {
        try expectApproxEqAbs(output[k].re, output[n - k].re, tolerance * @as(T, @floatFromInt(n)));
        try expectApproxEqAbs(output[k].im, -output[n - k].im, tolerance * @as(T, @floatFromInt(n)));
    }
    try expect(output[n / 2].im == @as(T, 0.0));
}

test "fft fills the whole output and matches DFT f32" {
    try testFftContractGeneric(f32);
}

test "fft fills the whole output and matches DFT f64" {
    try testFftContractGeneric(f64);
}

test "fft rejects mismatched buffer lengths" {
    const allocator = std.testing.allocator;
    var input = [_]f64{ 1.0, 2.0, 3.0, 4.0 };
    var exact: [4]std.math.Complex(f64) = undefined;
    var too_long: [8]std.math.Complex(f64) = undefined;
    var too_short: [2]std.math.Complex(f64) = undefined;

    try fft(f64, allocator, &input, &exact);
    try std.testing.expectError(error.BufferSizeMismatch, fft(f64, allocator, &input, &too_long));
    try std.testing.expectError(error.BufferSizeMismatch, fft(f64, allocator, &input, &too_short));

    var empty: [0]std.math.Complex(f64) = undefined;
    try fft(f64, allocator, &[_]f64{}, &empty);
    try std.testing.expectError(error.BufferSizeMismatch, fft(f64, allocator, &[_]f64{}, &too_short));
}

test "fft odd length contract" {
    const allocator = std.testing.allocator;
    const n: usize = 65;

    const input = try allocator.alloc(f64, n);
    defer allocator.free(input);
    const output = try allocator.alloc(std.math.Complex(f64), n);
    defer allocator.free(output);
    for (0..n) |i| {
        input[i] = @sin(@as(f64, @floatFromInt(i)) * 0.37) + 0.2;
        output[i] = .{ .re = 1e30, .im = -1e30 };
    }

    try fft(f64, allocator, input, output);

    const reference = try allocator.alloc(std.math.Complex(f64), n);
    defer allocator.free(reference);
    const expected = try allocator.alloc(std.math.Complex(f64), n);
    defer allocator.free(expected);
    for (0..n) |i| reference[i] = .{ .re = input[i], .im = 0.0 };
    dft(f64, reference, expected);

    // 奇数长度没有 Nyquist；上半谱从 bin (n+1)/2 开始由共轭对称补全。
    for (0..n) |k| {
        try expectApproxEqAbs(expected[k].re, output[k].re, 1e-8 * @as(f64, @floatFromInt(n)));
        try expectApproxEqAbs(expected[k].im, output[k].im, 1e-8 * @as(f64, @floatFromInt(n)));
    }
    for (1..(n + 1) / 2) |k| {
        try expectApproxEqAbs(output[k].re, output[n - k].re, 1e-8 * @as(f64, @floatFromInt(n)));
        try expectApproxEqAbs(output[k].im, -output[n - k].im, 1e-8 * @as(f64, @floatFromInt(n)));
    }
}
