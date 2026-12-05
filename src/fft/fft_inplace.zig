const std = @import("std");
const fft_radix2 = @import("fft_radix2.zig");
const fft_radix4 = @import("fft_radix4.zig");
const fft_mixed = @import("fft_mixed.zig");
const fft_parallel = @import("fft_parallel.zig");
const fft_utils = @import("utils.zig");

// 阈值只在 fft_parallel 里定义一次，这里只做转发。
pub const PARALLEL_THRESHOLD = fft_parallel.PARALLEL_THRESHOLD;
pub const HUGE_DATA_THRESHOLD = fft_parallel.HUGE_DATA_THRESHOLD;
pub const SIMD_THRESHOLD = 64;
pub const RADIX4_THRESHOLD = 256;

/// 泛型就地 FFT：按长度选择 Radix-2/4、Bluestein 或小尺寸 DFT。
pub fn fftInPlace(comptime T: type, allocator: std.mem.Allocator, data: []std.math.Complex(T)) error{ InvalidSize, OutOfMemory }!void {
    const n = data.len;
    if (n >= HUGE_DATA_THRESHOLD) {
        try fft_parallel.fftHugeDataParallel(T, allocator, data);
    } else if (n >= PARALLEL_THRESHOLD and fft_utils.isPowerOfTwo(n)) {
        try fft_parallel.fftParallelSIMD(T, allocator, data);
    } else if (n >= RADIX4_THRESHOLD and fft_utils.isPowerOfFour(n)) {
        try fft_radix4.fftRadix4SIMD(T, data);
    } else if (n >= SIMD_THRESHOLD and fft_utils.isPowerOfTwo(n)) {
        try fft_radix2.fftRadix2SIMD(T, data);
    } else if (fft_utils.isPowerOfFour(n)) {
        try fft_radix4.fftRadix4(T, data);
    } else if (fft_utils.isPowerOfTwo(n)) {
        try fft_radix2.fftRadix2(T, data);
    } else {
        try fft_mixed.fftMixedRadix(T, allocator, data);
    }
}
