//! 大数据路径的算法选择。
//!
//! 注意：这里的 “Parallel” 目前仍是串行实现（没有线程池）；保留命名是为了
//! 不破坏既有调用点，真正的并行化在 ROADMAP 的 P1-6。

const std = @import("std");
const fft_radix2 = @import("fft_radix2.zig");
const fft_radix4 = @import("fft_radix4.zig");
const fft_mixed = @import("fft_mixed.zig");
const fft_utils = @import("utils.zig");

pub const PARALLEL_THRESHOLD = 16384;
pub const HUGE_DATA_THRESHOLD = 1_000_000;

pub const Error = error{ InvalidSize, OutOfMemory };

pub fn fftParallelSIMD(comptime T: type, allocator: std.mem.Allocator, data: []std.math.Complex(T)) Error!void {
    _ = allocator;
    if (fft_utils.isPowerOfFour(data.len)) {
        try fft_radix4.fftRadix4SIMD(T, data);
    } else {
        try fft_radix2.fftRadix2SIMD(T, data);
    }
}

pub fn fftHugeDataParallel(comptime T: type, allocator: std.mem.Allocator, data: []std.math.Complex(T)) Error!void {
    const n = data.len;
    if (fft_utils.isPowerOfFour(n)) {
        try fft_radix4.fftRadix4SIMD(T, data);
    } else if (fft_utils.isPowerOfTwo(n)) {
        try fft_radix2.fftRadix2SIMD(T, data);
    } else {
        try fft_mixed.fftMixedRadix(T, allocator, data);
    }
}

const expect = std.testing.expect;

test "Parallel FFT threshold logic" {
    try expect(PARALLEL_THRESHOLD == 16384);
    try expect(HUGE_DATA_THRESHOLD == 1_000_000);
}

fn testParallelEdgeGeneric(comptime T: type) !void {
    var empty: [0]std.math.Complex(T) = undefined;
    try fftParallelSIMD(T, std.testing.allocator, empty[0..]);

    var one = [_]std.math.Complex(T){std.math.Complex(T){ .re = @as(T, 7.0), .im = @as(T, 0.0) }};
    try fftParallelSIMD(T, std.testing.allocator, one[0..]);
    try expect(one[0].re == @as(T, 7.0));

    var not_pow2 = [_]std.math.Complex(T){ std.math.Complex(T){ .re = @as(T, 1.0), .im = @as(T, 0.0) }, std.math.Complex(T){ .re = @as(T, 2.0), .im = @as(T, 0.0) }, std.math.Complex(T){ .re = @as(T, 3.0), .im = @as(T, 0.0) } };
    const result = fftParallelSIMD(T, std.testing.allocator, not_pow2[0..]) catch |err| err;
    try expect(result == error.InvalidSize);
}

test "Parallel FFT edge cases f32" {
    try testParallelEdgeGeneric(f32);
}
test "Parallel FFT edge cases f64" {
    try testParallelEdgeGeneric(f64);
}
