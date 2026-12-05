//! 批量 FFT 的 SIMD 原型：4 个等长 Radix-4 变换放在 @Vector(4) 的 4 条 lane 上。

const std = @import("std");
const math = std.math;
const fft_utils = @import("utils.zig");
const fft_inplace = @import("fft_inplace.zig");

const Complex = std.math.Complex;
pub const Error = error{ InvalidSize, OutOfMemory };

fn lane(comptime T: type) type {
    return @Vector(4, T);
}

/// 处理 `data` 中连续的 4 个 n 点块；n 必须是 4 的幂，data.len 必须是 4*n。
pub fn fftBatch4(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), n: usize) Error!void {
    if (n <= 1 or !fft_utils.isPowerOfFour(n) or data.len != 4 * n) return error.InvalidSize;

    const L = lane(T);
    const re = try allocator.alloc(L, n);
    defer allocator.free(re);
    const im = try allocator.alloc(L, n);
    defer allocator.free(im);
    const tw_r = try allocator.alloc(T, n / 2);
    defer allocator.free(tw_r);
    const tw_i = try allocator.alloc(T, n / 2);
    defer allocator.free(tw_i);

    for (0..n) |i| {
        re[i] = .{ data[i].re, data[n + i].re, data[2 * n + i].re, data[3 * n + i].re };
        im[i] = .{ data[i].im, data[n + i].im, data[2 * n + i].im, data[3 * n + i].im };
    }

    fft_utils.bitReversePermuteGeneric(L, re, 4);
    fft_utils.bitReversePermuteGeneric(L, im, 4);

    var stage_size: usize = 4;
    while (stage_size <= n) : (stage_size *= 4) {
        const quarter = stage_size / 4;
        const half = stage_size / 2;
        const base_angle = -2.0 * math.pi / @as(f64, @floatFromInt(stage_size));
        for (0..half) |j| {
            const angle = base_angle * @as(f64, @floatFromInt(j));
            tw_r[j] = @floatCast(@cos(angle));
            tw_i[j] = @floatCast(@sin(angle));
        }

        var group_start: usize = 0;
        while (group_start < n) : (group_start += stage_size) {
            for (0..quarter) |k| {
                const w1r: L = @splat(tw_r[k]);
                const w1i: L = @splat(tw_i[k]);
                const w2r: L = @splat(tw_r[2 * k]);
                const w2i: L = @splat(tw_i[2 * k]);
                const third = 3 * k;
                const w3r: L = if (third < half) @splat(tw_r[third]) else @splat(-tw_r[third - half]);
                const w3i: L = if (third < half) @splat(tw_i[third]) else @splat(-tw_i[third - half]);

                const idx0 = group_start + k;
                const idx1 = idx0 + quarter;
                const idx2 = idx1 + quarter;
                const idx3 = idx2 + quarter;

                const x0r = re[idx0];
                const x0i = im[idx0];
                const x1r = re[idx1] * w1r - im[idx1] * w1i;
                const x1i = re[idx1] * w1i + im[idx1] * w1r;
                const x2r = re[idx2] * w2r - im[idx2] * w2i;
                const x2i = re[idx2] * w2i + im[idx2] * w2r;
                const x3r = re[idx3] * w3r - im[idx3] * w3i;
                const x3i = re[idx3] * w3i + im[idx3] * w3r;

                const t0r = x0r + x2r;
                const t0i = x0i + x2i;
                const t1r = x1r + x3r;
                const t1i = x1i + x3i;
                const t2r = x0r - x2r;
                const t2i = x0i - x2i;
                const t3r = x1r - x3r;
                const t3i = x1i - x3i;

                re[idx0] = t0r + t1r;
                im[idx0] = t0i + t1i;
                re[idx1] = t2r + t3i;
                im[idx1] = t2i - t3r;
                re[idx2] = t0r - t1r;
                im[idx2] = t0i - t1i;
                re[idx3] = t2r - t3i;
                im[idx3] = t2i + t3r;
            }
        }
    }

    for (0..n) |i| {
        data[i] = .{ .re = re[i][0], .im = im[i][0] };
        data[n + i] = .{ .re = re[i][1], .im = im[i][1] };
        data[2 * n + i] = .{ .re = re[i][2], .im = im[i][2] };
        data[3 * n + i] = .{ .re = re[i][3], .im = im[i][3] };
    }
}

/// 若块数是 4 的倍数，逐组调用 SIMD 内核；返回处理的块数。
pub fn fftBatchSimd(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), n: usize) Error!usize {
    if (n == 0 or data.len % n != 0) return error.InvalidSize;
    const blocks = data.len / n;
    if (blocks < 4) return error.InvalidSize;
    if (!fft_utils.isPowerOfFour(n)) return error.InvalidSize;

    const groups = blocks / 4;
    for (0..groups) |g| {
        try fftBatch4(T, allocator, data[g * 4 * n .. (g + 1) * 4 * n], n);
    }
    return groups * 4;
}

const expectApproxEqAbs = std.testing.expectApproxEqAbs;

fn testBatch4(comptime T: type, n: usize) !void {
    const allocator = std.testing.allocator;
    const data = try allocator.alloc(Complex(T), 4 * n);
    defer allocator.free(data);
    const reference = try allocator.alloc(Complex(T), 4 * n);
    defer allocator.free(reference);

    var prng = std.Random.DefaultPrng.init(0x5A5A + n);
    const random = prng.random();
    for (data) |*v| {
        v.* = .{
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
    }
    @memcpy(reference, data);

    try fftBatch4(T, allocator, data, n);
    for (0..4) |b| {
        try fft_inplace.fftInPlace(T, allocator, reference[b * n .. (b + 1) * n]);
    }

    const scale: T = (if (T == f32) 1e-4 else 1e-10) * @as(T, @floatFromInt(n));
    for (0..4 * n) |i| {
        try expectApproxEqAbs(reference[i].re, data[i].re, scale);
        try expectApproxEqAbs(reference[i].im, data[i].im, scale);
    }
}

test "batch4 SIMD matches AoS f64" {
    for ([_]usize{ 16, 64, 256, 1024 }) |n| try testBatch4(f64, n);
}
test "batch4 SIMD matches AoS f32" {
    for ([_]usize{ 16, 64, 256, 1024 }) |n| try testBatch4(f32, n);
}
