//! 逆 FFT：共轭 → 正向 FFT → 共轭并除以 N。
//! 复用 fftInPlace 的算法选择，因此支持任意长度，而不只是 2/4 的幂。

const std = @import("std");
const fft_inplace = @import("fft_inplace.zig");

pub const Error = error{ InvalidSize, OutOfMemory };

pub fn ifftInPlace(comptime T: type, allocator: std.mem.Allocator, data: []std.math.Complex(T)) Error!void {
    const n = data.len;
    if (n == 0) return;

    for (data) |*v| v.im = -v.im;
    try fft_inplace.fftInPlace(T, allocator, data);

    const inv = @as(T, 1.0) / @as(T, @floatFromInt(n));
    for (data) |*v| {
        v.re *= inv;
        v.im = -v.im * inv;
    }
}

const expectApproxEqAbs = std.testing.expectApproxEqAbs;
const expectApproxEqRel = std.testing.expectApproxEqRel;

fn testIFFTCorrectnessGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-6) else @as(T, 1e-12);

    var data = [_]std.math.Complex(T){
        std.math.Complex(T){ .re = @as(T, 1.0), .im = @as(T, 0.0) },
        std.math.Complex(T){ .re = @as(T, 0.0), .im = @as(T, 0.0) },
        std.math.Complex(T){ .re = @as(T, -1.0), .im = @as(T, 0.0) },
        std.math.Complex(T){ .re = @as(T, 0.0), .im = @as(T, 0.0) },
    };
    try ifftInPlace(T, allocator, &data);
    try expectApproxEqRel(data[0].re, @as(T, 0.0), tolerance);
}

test "IFFT correctness f32" {
    try testIFFTCorrectnessGeneric(f32);
}
test "IFFT correctness f64" {
    try testIFFTCorrectnessGeneric(f64);
}

/// 任意长度的 FFT-IFFT 往返。旧实现只支持 2/4 的幂，这些长度会直接报错。
fn testIFFTArbitraryLengthGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);
    const sizes = [_]usize{ 1000, 1009, 1024, 1200 };

    var prng = std.Random.DefaultPrng.init(424242);
    const random = prng.random();

    for (sizes) |size| {
        const original = try allocator.alloc(std.math.Complex(T), size);
        defer allocator.free(original);
        const data = try allocator.alloc(std.math.Complex(T), size);
        defer allocator.free(data);

        for (0..size) |i| {
            original[i] = std.math.Complex(T){
                .re = @floatCast(random.float(f64) * 10.0 - 5.0),
                .im = @floatCast(random.float(f64) * 10.0 - 5.0),
            };
            data[i] = original[i];
        }

        try fft_inplace.fftInPlace(T, allocator, data);
        try ifftInPlace(T, allocator, data);

        for (0..size) |i| {
            try expectApproxEqAbs(original[i].re, data[i].re, tolerance);
            try expectApproxEqAbs(original[i].im, data[i].im, tolerance);
        }
    }
}

test "IFFT arbitrary length round trip f32" {
    try testIFFTArbitraryLengthGeneric(f32);
}
test "IFFT arbitrary length round trip f64" {
    try testIFFTArbitraryLengthGeneric(f64);
}

fn testIFFTEdgeGeneric(comptime T: type) !void {
    const tolerance: T = if (T == f32) @as(T, 1e-6) else @as(T, 1e-12);
    var empty: [0]std.math.Complex(T) = undefined;
    try ifftInPlace(T, std.testing.allocator, empty[0..]);

    var one = [_]std.math.Complex(T){std.math.Complex(T){ .re = @as(T, 7.0), .im = @as(T, 0.0) }};
    try ifftInPlace(T, std.testing.allocator, one[0..]);
    try expectApproxEqRel(one[0].re, @as(T, 7.0), tolerance);
}

test "IFFT edge cases f32" {
    try testIFFTEdgeGeneric(f32);
}
test "IFFT edge cases f64" {
    try testIFFTEdgeGeneric(f64);
}
