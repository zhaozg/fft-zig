//! Bluestein（chirp-z）任意长度 FFT，以及可复用的 Plan。

const std = @import("std");
const math = std.math;
const fft_utils = @import("utils.zig");
const fft_radix2 = @import("fft_radix2.zig");
const fft_radix4 = @import("fft_radix4.zig");
const fft_radix2split = @import("fft_radix2split.zig");

const Complex = std.math.Complex;
pub const Error = error{ InvalidSize, OutOfMemory };

fn chirpFactor(comptime T: type, k: usize, n: usize) Complex(T) {
    const kk: u128 = @as(u128, k) * @as(u128, k);
    const period: u128 = @as(u128, n) * 2;
    const reduced: u128 = kk % period;
    const phase: f64 = math.pi * @as(f64, @floatFromInt(reduced)) / @as(f64, @floatFromInt(n));
    return Complex(T){
        .re = @floatCast(@cos(phase)),
        .im = @floatCast(-@sin(phase)),
    };
}

fn pow2Fft(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (fft_utils.isPowerOfFour(n)) {
        return fft_radix4.fftRadix4InPlace(T, allocator, data);
    }
    if (n >= 2 and fft_utils.isPowerOfFour(n / 2)) {
        return fft_radix2split.fftSplitInPlace(T, allocator, data);
    }
    return fft_radix2.fftRadix2Unrolled(T, data);
}

fn ifftPow2InPlace(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (n == 0) return;
    for (data) |*v| v.im = -v.im;
    try pow2Fft(T, allocator, data);
    const scale = @as(T, 1.0) / @as(T, @floatFromInt(n));
    for (data) |*v| {
        v.re *= scale;
        v.im = -v.im * scale;
    }
}

/// 预计算 chirp、`FFT(b)` 和工作区；`transform` 不再分配。
pub fn Plan(comptime T: type) type {
    return struct {
        const Self = @This();

        allocator: std.mem.Allocator,
        n: usize,
        m: usize,
        chirp: []Complex(T),
        kernel: []Complex(T),
        work: []Complex(T),

        pub fn init(allocator: std.mem.Allocator, n: usize) Error!Self {
            if (n <= 1) return error.InvalidSize;

            const m = fft_utils.nextPowerOfTwo(2 * n - 1);
            const chirp = try allocator.alloc(Complex(T), n);
            errdefer allocator.free(chirp);
            const kernel = try allocator.alloc(Complex(T), m);
            errdefer allocator.free(kernel);
            const work = try allocator.alloc(Complex(T), m);
            errdefer allocator.free(work);

            for (0..n) |k| chirp[k] = chirpFactor(T, k, n);

            for (0..n) |k| {
                kernel[k] = Complex(T){ .re = chirp[k].re, .im = -chirp[k].im };
            }
            for (1..n) |k| kernel[m - k] = kernel[k];
            for (n..(m - n + 1)) |k| kernel[k] = Complex(T){ .re = 0.0, .im = 0.0 };

            try pow2Fft(T, allocator, kernel);

            return .{
                .allocator = allocator,
                .n = n,
                .m = m,
                .chirp = chirp,
                .kernel = kernel,
                .work = work,
            };
        }

        pub fn deinit(self: *Self) void {
            self.allocator.free(self.chirp);
            self.allocator.free(self.kernel);
            self.allocator.free(self.work);
            self.* = undefined;
        }

        pub fn transform(self: *Self, data: []Complex(T)) Error!void {
            if (data.len != self.n) return error.InvalidSize;

            for (0..self.n) |k| self.work[k] = data[k].mul(self.chirp[k]);
            for (self.n..self.m) |k| self.work[k] = Complex(T){ .re = 0.0, .im = 0.0 };

            try pow2Fft(T, self.allocator, self.work);
            for (0..self.m) |k| self.work[k] = self.work[k].mul(self.kernel[k]);
            try ifftPow2InPlace(T, self.allocator, self.work);
            for (0..self.n) |k| data[k] = self.work[k].mul(self.chirp[k]);
        }
    };
}

/// 无状态 Bluestein：内部建一次 Plan 后执行。
pub fn fftInPlace(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (n <= 1) return;
    var plan = try Plan(T).init(allocator, n);
    defer plan.deinit();
    try plan.transform(data);
}
