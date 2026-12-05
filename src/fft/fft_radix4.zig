//! Radix-4 FFT，按 stage 预计算 twiddle，避免每个蝶形都调用三角函数。

const std = @import("std");
const math = std.math;
const fft_utils = @import("utils.zig");

const isPowerOfFour = fft_utils.isPowerOfFour;
const Complex = std.math.Complex;

pub const Error = error{ InvalidSize, OutOfMemory };

fn negate(comptime T: type, z: Complex(T)) Complex(T) {
    return Complex(T){ .re = -z.re, .im = -z.im };
}

pub fn fftRadix4InPlace(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (n <= 1) return;
    if (!isPowerOfFour(n)) return error.InvalidSize;

    fft_utils.bitReversePermuteGeneric(Complex(T), data, 4);

    // 最大 stage 需要 n/2 个 W_stage^j；所有 stage 复用这一块。
    const twiddle = try allocator.alloc(Complex(T), n / 2);
    defer allocator.free(twiddle);

    var stage_size: usize = 4;
    while (stage_size <= n) : (stage_size *= 4) {
        const quarter_stage = stage_size / 4;
        const half_stage = stage_size / 2;

        // 每级只算 O(stage) 个三角函数，而不是每个蝶形算 3 次。
        const base_angle = -2.0 * math.pi / @as(T, @floatFromInt(stage_size));
        for (0..half_stage) |j| {
            const angle = base_angle * @as(T, @floatFromInt(j));
            twiddle[j] = Complex(T){
                .re = math.cos(angle),
                .im = math.sin(angle),
            };
        }

        var group_start: usize = 0;
        while (group_start < n) : (group_start += stage_size) {
            for (0..quarter_stage) |k| {
                const w1 = twiddle[k];
                const w2 = twiddle[2 * k];
                const third = 3 * k;
                // W^(3k) = -W^(3k - stage/2)，因为 W^(stage/2) = -1。
                const w3 = if (third < half_stage)
                    twiddle[third]
                else
                    negate(T, twiddle[third - half_stage]);

                const idx0 = group_start + k;
                const idx1 = idx0 + quarter_stage;
                const idx2 = idx1 + quarter_stage;
                const idx3 = idx2 + quarter_stage;

                const x0 = data[idx0];
                const x1_w1 = Complex(T){
                    .re = w1.re * data[idx1].re - w1.im * data[idx1].im,
                    .im = w1.re * data[idx1].im + w1.im * data[idx1].re,
                };
                const x2_w2 = Complex(T){
                    .re = w2.re * data[idx2].re - w2.im * data[idx2].im,
                    .im = w2.re * data[idx2].im + w2.im * data[idx2].re,
                };
                const x3_w3 = Complex(T){
                    .re = w3.re * data[idx3].re - w3.im * data[idx3].im,
                    .im = w3.re * data[idx3].im + w3.im * data[idx3].re,
                };

                const temp0 = Complex(T){ .re = x0.re + x2_w2.re, .im = x0.im + x2_w2.im };
                const temp1 = Complex(T){ .re = x1_w1.re + x3_w3.re, .im = x1_w1.im + x3_w3.im };
                const temp2 = Complex(T){ .re = x0.re - x2_w2.re, .im = x0.im - x2_w2.im };
                const temp3 = Complex(T){ .re = x1_w1.re - x3_w3.re, .im = x1_w1.im - x3_w3.im };

                data[idx0] = Complex(T){ .re = temp0.re + temp1.re, .im = temp0.im + temp1.im };
                data[idx1] = Complex(T){ .re = temp2.re + temp3.im, .im = temp2.im - temp3.re };
                data[idx2] = Complex(T){ .re = temp0.re - temp1.re, .im = temp0.im - temp1.im };
                data[idx3] = Complex(T){ .re = temp2.re - temp3.im, .im = temp2.im + temp3.re };
            }
        }
    }
}

pub fn fftRadix4(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T)) Error!void {
    const n = data.len;
    if (n == 0) return error.InvalidSize;
    if (n == 1) return; // Identity transform
    if (!isPowerOfFour(n)) return error.InvalidSize;
    try fftRadix4InPlace(T, allocator, data);
}

const expect = std.testing.expect;
const expectApproxEqRel = std.testing.expectApproxEqRel;

fn testRadix4BitReverseGeneric(comptime T: type) !void {
    var test_data = [_]Complex(T){
        Complex(T){ .re = @as(T, 0.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 1.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 2.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 3.0), .im = @as(T, 0.0) },
    };
    fft_utils.bitReversePermuteGeneric(Complex(T), test_data[0..], 4);

    // 4点基4反转应为 0,1,2,3 不变
    try expect(test_data[0].re == @as(T, 0.0));
    try expect(test_data[1].re == @as(T, 1.0));
    try expect(test_data[2].re == @as(T, 2.0));
    try expect(test_data[3].re == @as(T, 3.0));
}

test "Radix-4 FFT bit-reversal f32" {
    try testRadix4BitReverseGeneric(f32);
}
test "Radix-4 FFT bit-reversal f64" {
    try testRadix4BitReverseGeneric(f64);
}

fn testRadix4EdgeGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    var one = [_]Complex(T){Complex(T){ .re = @as(T, 7.0), .im = @as(T, 0.0) }};
    try fftRadix4(T, allocator, one[0..]);
    try expect(one[0].re == @as(T, 7.0));
    try expect(one[0].im == @as(T, 0.0));

    var not_pow4 = [_]Complex(T){
        Complex(T){ .re = @as(T, 1.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 2.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 3.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 4.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 5.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 6.0), .im = @as(T, 0.0) },
    };
    if (fftRadix4(T, allocator, not_pow4[0..]) catch |err| err == error.InvalidSize) {
        // ok
    } else {
        try expect(false);
    }

    var four = [_]Complex(T){
        Complex(T){ .re = @as(T, 1.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 2.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 3.0), .im = @as(T, 0.0) },
        Complex(T){ .re = @as(T, 4.0), .im = @as(T, 0.0) },
    };
    try fftRadix4(T, allocator, four[0..]);
}

test "Radix-4 FFT edge cases f32" {
    try testRadix4EdgeGeneric(f32);
}
test "Radix-4 FFT edge cases f64" {
    try testRadix4EdgeGeneric(f64);
}

fn testRadix4VsDftGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;
    const n: usize = 64;
    const tolerance: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);

    const data = try allocator.alloc(Complex(T), n);
    defer allocator.free(data);
    const reference = try allocator.alloc(Complex(T), n);
    defer allocator.free(reference);
    var prng = std.Random.DefaultPrng.init(17);
    const random = prng.random();
    for (0..n) |i| {
        data[i] = Complex(T){
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
        reference[i] = data[i];
    }

    try fftRadix4InPlace(T, allocator, data);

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
        try expectApproxEqRel(expected_re, data[k].re, tolerance * @as(T, @floatFromInt(n)));
        try expectApproxEqRel(expected_im, data[k].im, tolerance * @as(T, @floatFromInt(n)));
    }
}

test "Radix-4 FFT full spectrum f32" {
    try testRadix4VsDftGeneric(f32);
}
test "Radix-4 FFT full spectrum f64" {
    try testRadix4VsDftGeneric(f64);
}
