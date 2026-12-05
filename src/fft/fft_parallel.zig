//! 大数据路径的算法选择。
//!
//! 这里是串行实现：没有线程池，也没有 SIMD 内建。函数名不再使用
//! "Parallel/SIMD"，避免与实现不符。

const std = @import("std");
const fft_radix2 = @import("fft_radix2.zig");
const fft_radix4 = @import("fft_radix4.zig");
const fft_mixed = @import("fft_mixed.zig");
const fft_radix2split = @import("fft_radix2split.zig");
const fft_utils = @import("utils.zig");

pub const PARALLEL_THRESHOLD = 16384;
pub const HUGE_DATA_THRESHOLD = 1_000_000;

pub const Error = error{ InvalidSize, OutOfMemory };

pub fn fftPow2Auto(comptime T: type, allocator: std.mem.Allocator, data: []std.math.Complex(T)) Error!void {
    if (fft_utils.isPowerOfFour(data.len)) {
        try fft_radix4.fftRadix4InPlace(T, allocator, data);
    } else if (data.len >= fft_radix2split.THRESHOLD) {
        try fft_radix2split.fftSplitInPlace(T, allocator, data);
    } else {
        try fft_radix2.fftRadix2Unrolled(T, data);
    }
}

pub fn fftLargeAuto(comptime T: type, allocator: std.mem.Allocator, data: []std.math.Complex(T)) Error!void {
    const n = data.len;
    if (fft_utils.isPowerOfFour(n)) {
        try fft_radix4.fftRadix4InPlace(T, allocator, data);
    } else if (fft_utils.isPowerOfTwo(n)) {
        if (n >= fft_radix2split.THRESHOLD) {
            try fft_radix2split.fftSplitInPlace(T, allocator, data);
        } else {
            try fft_radix2.fftRadix2Unrolled(T, data);
        }
    } else {
        try fft_mixed.fftMixedRadix(T, allocator, data);
    }
}

const expect = std.testing.expect;

test "Auto dispatch FFT threshold logic" {
    try expect(PARALLEL_THRESHOLD == 16384);
    try expect(HUGE_DATA_THRESHOLD == 1_000_000);
}

fn testParallelEdgeGeneric(comptime T: type) !void {
    var empty: [0]std.math.Complex(T) = undefined;
    try fftPow2Auto(T, std.testing.allocator, empty[0..]);

    var one = [_]std.math.Complex(T){std.math.Complex(T){ .re = @as(T, 7.0), .im = @as(T, 0.0) }};
    try fftPow2Auto(T, std.testing.allocator, one[0..]);
    try expect(one[0].re == @as(T, 7.0));

    var not_pow2 = [_]std.math.Complex(T){ std.math.Complex(T){ .re = @as(T, 1.0), .im = @as(T, 0.0) }, std.math.Complex(T){ .re = @as(T, 2.0), .im = @as(T, 0.0) }, std.math.Complex(T){ .re = @as(T, 3.0), .im = @as(T, 0.0) } };
    const result = fftPow2Auto(T, std.testing.allocator, not_pow2[0..]) catch |err| err;
    try expect(result == error.InvalidSize);
}

test "Auto dispatch FFT edge cases f32" {
    try testParallelEdgeGeneric(f32);
}
test "Auto dispatch FFT edge cases f64" {
    try testParallelEdgeGeneric(f64);
}
