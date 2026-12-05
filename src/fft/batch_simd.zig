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

/// 可复用的 4 块批量 SIMD Plan；`transform` 不分配。
pub fn Batch4Plan(comptime T: type) type {
    return struct {
        const Self = @This();
        const L = lane(T);

        allocator: std.mem.Allocator,
        n: usize,
        re: []L,
        im: []L,
        tw_r: []T,
        tw_i: []T,

        pub fn init(allocator: std.mem.Allocator, n: usize) Error!Self {
            if (n <= 1 or !fft_utils.isPowerOfFour(n)) return error.InvalidSize;
            const re = try allocator.alloc(L, n);
            errdefer allocator.free(re);
            const im = try allocator.alloc(L, n);
            errdefer allocator.free(im);
            const tw_r = try allocator.alloc(T, n / 2);
            errdefer allocator.free(tw_r);
            const tw_i = try allocator.alloc(T, n / 2);
            errdefer allocator.free(tw_i);

            return .{
                .allocator = allocator,
                .n = n,
                .re = re,
                .im = im,
                .tw_r = tw_r,
                .tw_i = tw_i,
            };
        }

        pub fn deinit(self: *Self) void {
            self.allocator.free(self.re);
            self.allocator.free(self.im);
            self.allocator.free(self.tw_r);
            self.allocator.free(self.tw_i);
            self.* = undefined;
        }

        /// data 必须是 4 个连续的 n 点块；结果留在 re/im 的 lane 布局。
        pub fn transformLanes(self: *Self, data: []Complex(T)) Error!void {
            const n = self.n;
            if (data.len != 4 * n) return error.InvalidSize;

            for (0..n) |i| {
                self.re[i] = .{ data[i].re, data[n + i].re, data[2 * n + i].re, data[3 * n + i].re };
                self.im[i] = .{ data[i].im, data[n + i].im, data[2 * n + i].im, data[3 * n + i].im };
            }

            fft_utils.bitReversePermuteGeneric(L, self.re, 4);
            fft_utils.bitReversePermuteGeneric(L, self.im, 4);

            var stage_size: usize = 4;
            while (stage_size <= n) : (stage_size *= 4) {
                const quarter = stage_size / 4;
                const half = stage_size / 2;
                const base_angle = -2.0 * math.pi / @as(f64, @floatFromInt(stage_size));
                for (0..half) |j| {
                    const angle = base_angle * @as(f64, @floatFromInt(j));
                    self.tw_r[j] = @floatCast(@cos(angle));
                    self.tw_i[j] = @floatCast(@sin(angle));
                }

                var group_start: usize = 0;
                while (group_start < n) : (group_start += stage_size) {
                    for (0..quarter) |k| {
                        const w1r: L = @splat(self.tw_r[k]);
                        const w1i: L = @splat(self.tw_i[k]);
                        const w2r: L = @splat(self.tw_r[2 * k]);
                        const w2i: L = @splat(self.tw_i[2 * k]);
                        const third = 3 * k;
                        const w3r: L = if (third < half) @splat(self.tw_r[third]) else @splat(-self.tw_r[third - half]);
                        const w3i: L = if (third < half) @splat(self.tw_i[third]) else @splat(-self.tw_i[third - half]);

                        const idx0 = group_start + k;
                        const idx1 = idx0 + quarter;
                        const idx2 = idx1 + quarter;
                        const idx3 = idx2 + quarter;

                        const x0r = self.re[idx0];
                        const x0i = self.im[idx0];
                        const x1r = self.re[idx1] * w1r - self.im[idx1] * w1i;
                        const x1i = self.re[idx1] * w1i + self.im[idx1] * w1r;
                        const x2r = self.re[idx2] * w2r - self.im[idx2] * w2i;
                        const x2i = self.re[idx2] * w2i + self.im[idx2] * w2r;
                        const x3r = self.re[idx3] * w3r - self.im[idx3] * w3i;
                        const x3i = self.re[idx3] * w3i + self.im[idx3] * w3r;

                        const t0r = x0r + x2r;
                        const t0i = x0i + x2i;
                        const t1r = x1r + x3r;
                        const t1i = x1i + x3i;
                        const t2r = x0r - x2r;
                        const t2i = x0i - x2i;
                        const t3r = x1r - x3r;
                        const t3i = x1i - x3i;

                        self.re[idx0] = t0r + t1r;
                        self.im[idx0] = t0i + t1i;
                        self.re[idx1] = t2r + t3i;
                        self.im[idx1] = t2i - t3r;
                        self.re[idx2] = t0r - t1r;
                        self.im[idx2] = t0i - t1i;
                        self.re[idx3] = t2r - t3i;
                        self.im[idx3] = t2i + t3r;
                    }
                }
            }
        }

        /// 执行并写回 AoS 数据。
        pub fn transform(self: *Self, data: []Complex(T)) Error!void {
            try self.transformLanes(data);
            const n = self.n;
            for (0..n) |i| {
                data[i] = .{ .re = self.re[i][0], .im = self.im[i][0] };
                data[n + i] = .{ .re = self.re[i][1], .im = self.im[i][1] };
                data[2 * n + i] = .{ .re = self.re[i][2], .im = self.im[i][2] };
                data[3 * n + i] = .{ .re = self.re[i][3], .im = self.im[i][3] };
            }
        }
    };
}

/// 一次性 4 块接口；内部建 Batch4Plan 后执行。
pub fn fftBatch4(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), n: usize) Error!void {
    var plan = try Batch4Plan(T).init(allocator, n);
    defer plan.deinit();
    try plan.transform(data);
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
