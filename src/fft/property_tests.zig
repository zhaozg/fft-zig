//! 随机/属性测试：覆盖各长度分类、实数/复数路径、往返和分配失败。

const std = @import("std");
const fft = @import("../fft.zig");
const fft_inplace = @import("fft_inplace.zig");
const ifft = @import("ifft.zig");

const Complex = std.math.Complex;
const expectApproxEqAbs = std.testing.expectApproxEqAbs;

fn dftReference(comptime T: type, allocator: std.mem.Allocator, input: []const Complex(T), out: []Complex(T)) !void {
    const n = input.len;
    const twiddle = try allocator.alloc(Complex(T), n);
    defer allocator.free(twiddle);
    for (0..n) |j| {
        const angle: f64 = -2.0 * std.math.pi * @as(f64, @floatFromInt(j)) / @as(f64, @floatFromInt(n));
        twiddle[j] = .{
            .re = @floatCast(@cos(angle)),
            .im = @floatCast(@sin(angle)),
        };
    }
    for (0..n) |k| {
        var re: f64 = 0.0;
        var im: f64 = 0.0;
        for (0..n) |j| {
            const w = twiddle[(k * j) % n];
            re += @as(f64, input[j].re) * @as(f64, w.re) - @as(f64, input[j].im) * @as(f64, w.im);
            im += @as(f64, input[j].re) * @as(f64, w.im) + @as(f64, input[j].im) * @as(f64, w.re);
        }
        out[k] = .{ .re = @floatCast(re), .im = @floatCast(im) };
    }
}

fn fillRandom(comptime T: type, data: []Complex(T), seed: u64) void {
    var prng = std.Random.DefaultPrng.init(seed);
    const random = prng.random();
    for (data) |*v| {
        v.* = .{
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
    }
}

fn checkAgainstDft(comptime T: type, allocator: std.mem.Allocator, n: usize) !void {
    const data = try allocator.alloc(Complex(T), n);
    defer allocator.free(data);
    const reference = try allocator.alloc(Complex(T), n);
    defer allocator.free(reference);
    const expected = try allocator.alloc(Complex(T), n);
    defer allocator.free(expected);

    fillRandom(T, data, 0xC0DE + n);
    @memcpy(reference, data);

    try fft_inplace.fftInPlace(T, allocator, data);
    try dftReference(T, allocator, reference, expected);

    const scale: f64 = (if (T == f32) 1e-4 else 1e-10) * @as(f64, @floatFromInt(n));
    for (0..n) |k| {
        try expectApproxEqAbs(@as(f64, expected[k].re), @as(f64, data[k].re), scale);
        try expectApproxEqAbs(@as(f64, expected[k].im), @as(f64, data[k].im), scale);
    }
}

test "random sizes vs DFT f64" {
    const allocator = std.testing.allocator;
    const sizes = [_]usize{ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 25, 32, 33, 49, 64, 100, 121, 128, 143, 256, 512 };
    for (sizes) |n| try checkAgainstDft(f64, allocator, n);
}

test "random sizes vs DFT f32" {
    const allocator = std.testing.allocator;
    const sizes = [_]usize{ 3, 5, 7, 15, 32, 33, 49, 64, 100, 121, 128, 143, 256 };
    for (sizes) |n| try checkAgainstDft(f32, allocator, n);
}

fn checkRoundTrip(comptime T: type, allocator: std.mem.Allocator, n: usize) !void {
    const original = try allocator.alloc(Complex(T), n);
    defer allocator.free(original);
    const data = try allocator.alloc(Complex(T), n);
    defer allocator.free(data);

    fillRandom(T, original, 0xBEEF + n);
    @memcpy(data, original);

    try fft_inplace.fftInPlace(T, allocator, data);
    try ifft.ifftInPlace(T, allocator, data);

    const scale: f64 = (if (T == f32) 1e-4 else 1e-9) * @as(f64, @floatFromInt(n));
    for (0..n) |i| {
        try expectApproxEqAbs(@as(f64, original[i].re), @as(f64, data[i].re), scale);
        try expectApproxEqAbs(@as(f64, original[i].im), @as(f64, data[i].im), scale);
    }
}

test "random size round trips f64" {
    const allocator = std.testing.allocator;
    for ([_]usize{ 1000, 1009, 1024, 1200, 2048, 4410 }) |n| try checkRoundTrip(f64, allocator, n);
}

test "random size round trips f32" {
    const allocator = std.testing.allocator;
    for ([_]usize{ 1000, 1200, 2048 }) |n| try checkRoundTrip(f32, allocator, n);
}

fn checkRealAgainstComplex(comptime T: type, allocator: std.mem.Allocator, n: usize) !void {
    const input = try allocator.alloc(T, n);
    defer allocator.free(input);
    var prng = std.Random.DefaultPrng.init(0xF00D + n);
    const random = prng.random();
    for (input) |*v| v.* = @floatCast(random.float(f64) * 2.0 - 1.0);

    const from_real = try allocator.alloc(Complex(T), n);
    defer allocator.free(from_real);
    const from_complex = try allocator.alloc(Complex(T), n);
    defer allocator.free(from_complex);
    for (0..n) |i| from_complex[i] = .{ .re = input[i], .im = 0 };

    try fft.fft(T, allocator, input, from_real);
    try fft_inplace.fftInPlace(T, allocator, from_complex);

    const scale: f64 = (if (T == f32) 1e-4 else 1e-10) * @as(f64, @floatFromInt(n));
    for (0..n) |k| {
        try expectApproxEqAbs(@as(f64, from_complex[k].re), @as(f64, from_real[k].re), scale);
        try expectApproxEqAbs(@as(f64, from_complex[k].im), @as(f64, from_real[k].im), scale);
    }
}

test "real fft matches complex fft f64" {
    const allocator = std.testing.allocator;
    for ([_]usize{ 7, 32, 65, 128, 255, 256, 257 }) |n| try checkRealAgainstComplex(f64, allocator, n);
}

test "real fft matches complex fft f32" {
    const allocator = std.testing.allocator;
    for ([_]usize{ 7, 64, 129, 256 }) |n| try checkRealAgainstComplex(f32, allocator, n);
}

fn fftAllocFailure(allocator: std.mem.Allocator) !void {
    var input: [64]f64 = undefined;
    for (&input, 0..) |*v, i| v.* = @sin(@as(f64, @floatFromInt(i)) * 0.1);
    var output: [64]Complex(f64) = undefined;
    try fft.fft(f64, allocator, &input, &output);
}

test "fft handles allocation failures" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, fftAllocFailure, .{});
}

fn planAllocFailure(allocator: std.mem.Allocator) !void {
    var plan = try fft.Plan(f64).init(allocator, 1024);
    defer plan.deinit();
    var data: [1024]Complex(f64) = undefined;
    for (&data, 0..) |*v, i| v.* = .{ .re = @floatFromInt(i), .im = 0 };
    try plan.transform(&data);
}

test "Plan handles allocation failures" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, planAllocFailure, .{});
}
