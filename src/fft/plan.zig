//! 可复用的 FFT Plan：固定长度、预分配 twiddle/scratch，transform 不再分配。
//!
//! 支持 4^k（Radix-4）和 2·4^k（拆半 + Radix-4）；其他长度回退到无状态的
//! `fftInPlace`。Plan 持有 scratch，不是线程安全的。

const std = @import("std");
const fft_utils = @import("utils.zig");
const fft_radix4 = @import("fft_radix4.zig");
const fft_inplace = @import("fft_inplace.zig");
const fft_bluestein = @import("bluestein.zig");
const fft_mixed = @import("fft_mixed.zig");

const Complex = std.math.Complex;
pub const Error = error{ InvalidSize, OutOfMemory };

const Kind = enum { radix4, split, bluestein, mixed, fallback };

fn smallestFactor(n: usize) usize {
    for ([_]usize{ 2, 3, 5, 7 }) |p| {
        if (n % p == 0) return p;
    }
    return 0;
}

pub fn Plan(comptime T: type) type {
    return struct {
        const Self = @This();

        allocator: std.mem.Allocator,
        n: usize,
        kind: Kind,
        radix4: ?fft_radix4.Radix4Plan(T) = null,
        bluestein: ?fft_bluestein.Plan(T) = null,
        even: []Complex(T) = &.{},
        odd: []Complex(T) = &.{},
        combine: []Complex(T) = &.{},
        mixed_scratch: []Complex(T) = &.{},

        /// 为固定长度 n 预分配 twiddle/scratch；n=0 返回 InvalidSize。
        pub fn init(allocator: std.mem.Allocator, n: usize) Error!Self {
            if (n == 0) return error.InvalidSize;

            if (fft_utils.isPowerOfFour(n)) {
                return .{
                    .allocator = allocator,
                    .n = n,
                    .kind = .radix4,
                    .radix4 = try fft_radix4.Radix4Plan(T).init(allocator, n),
                };
            }

            if (n % 2 == 0 and fft_utils.isPowerOfFour(n / 2)) {
                const m = n / 2;
                var radix4 = try fft_radix4.Radix4Plan(T).init(allocator, m);
                errdefer radix4.deinit();

                const even = try allocator.alloc(Complex(T), m);
                errdefer allocator.free(even);
                const odd = try allocator.alloc(Complex(T), m);
                errdefer allocator.free(odd);
                const combine = try allocator.alloc(Complex(T), m);
                errdefer allocator.free(combine);

                for (0..m) |k| {
                    const angle: f64 = -2.0 * std.math.pi * @as(f64, @floatFromInt(k)) / @as(f64, @floatFromInt(n));
                    combine[k] = Complex(T){
                        .re = @floatCast(@cos(angle)),
                        .im = @floatCast(@sin(angle)),
                    };
                }

                return .{
                    .allocator = allocator,
                    .n = n,
                    .kind = .split,
                    .radix4 = radix4,
                    .even = even,
                    .odd = odd,
                    .combine = combine,
                };
            }

            if (n > 32 and smallestFactor(n) == 0) {
                return .{
                    .allocator = allocator,
                    .n = n,
                    .kind = .bluestein,
                    .bluestein = try fft_bluestein.Plan(T).init(allocator, n),
                };
            }

            if (n > 32) {
                const scratch = try allocator.alloc(Complex(T), n);
                errdefer allocator.free(scratch);
                return .{
                    .allocator = allocator,
                    .n = n,
                    .kind = .mixed,
                    .mixed_scratch = scratch,
                };
            }

            return .{
                .allocator = allocator,
                .n = n,
                .kind = .fallback,
            };
        }

        /// 释放 Plan 持有的全部缓冲区。
        pub fn deinit(self: *Self) void {
            if (self.radix4) |*plan| plan.deinit();
            if (self.bluestein) |*plan| plan.deinit();
            if (self.even.len > 0) self.allocator.free(self.even);
            if (self.odd.len > 0) self.allocator.free(self.odd);
            if (self.combine.len > 0) self.allocator.free(self.combine);
            if (self.mixed_scratch.len > 0) self.allocator.free(self.mixed_scratch);
            self.* = undefined;
        }

        /// 原地变换；data.len 必须等于 init 时的 n。Plan 持有 scratch，不可重入；
        /// 同一个 Plan 不能跨线程共享，每个线程应独立 init。
        pub fn transform(self: *Self, data: []Complex(T)) Error!void {
            if (data.len != self.n) return error.InvalidSize;

            switch (self.kind) {
                .radix4 => {
                    if (self.radix4) |*plan| {
                        try plan.transform(data);
                    } else return error.InvalidSize;
                },
                .split => {
                    const m = self.n / 2;
                    if (self.radix4) |*plan| {
                        for (0..m) |k| {
                            self.even[k] = data[2 * k];
                            self.odd[k] = data[2 * k + 1];
                        }
                        try plan.transform(self.even);
                        try plan.transform(self.odd);
                        for (0..m) |k| {
                            const w = self.combine[k];
                            const t_re = w.re * self.odd[k].re - w.im * self.odd[k].im;
                            const t_im = w.re * self.odd[k].im + w.im * self.odd[k].re;
                            data[k] = Complex(T){ .re = self.even[k].re + t_re, .im = self.even[k].im + t_im };
                            data[k + m] = Complex(T){ .re = self.even[k].re - t_re, .im = self.even[k].im - t_im };
                        }
                    } else return error.InvalidSize;
                },
                .bluestein => {
                    if (self.bluestein) |*plan| {
                        try plan.transform(data);
                    } else return error.InvalidSize;
                },
                .mixed => try fft_mixed.fftMixedRadixWithScratch(T, self.allocator, data, self.mixed_scratch),
                .fallback => try fft_inplace.fftInPlace(T, self.allocator, data),
            }
        }
    };
}

const expectApproxEqAbs = std.testing.expectApproxEqAbs;

fn testPlanMatchesStateless(comptime T: type, n: usize) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-5) else @as(T, 1e-11);

    var plan = try Plan(T).init(allocator, n);
    defer plan.deinit();

    const from_plan = try allocator.alloc(Complex(T), n);
    defer allocator.free(from_plan);
    const from_stateless = try allocator.alloc(Complex(T), n);
    defer allocator.free(from_stateless);

    var prng = std.Random.DefaultPrng.init(0x9A11 + n);
    const random = prng.random();
    for (0..n) |i| {
        const v = Complex(T){
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
        from_plan[i] = v;
        from_stateless[i] = v;
    }

    try plan.transform(from_plan);
    try fft_inplace.fftInPlace(T, allocator, from_stateless);

    const scale = tolerance * @as(T, @floatFromInt(n));
    for (0..n) |i| {
        try expectApproxEqAbs(from_stateless[i].re, from_plan[i].re, scale);
        try expectApproxEqAbs(from_stateless[i].im, from_plan[i].im, scale);
    }

    try std.testing.expectError(error.InvalidSize, plan.transform(from_plan[0 .. n - 1]));
}

test "Plan matches stateless radix-4 f64 n=1024" {
    try testPlanMatchesStateless(f64, 1024);
}
test "Plan matches stateless split f64 n=512" {
    try testPlanMatchesStateless(f64, 512);
}
test "Plan matches stateless fallback f64 n=1000" {
    try testPlanMatchesStateless(f64, 1000);
}
test "Plan matches stateless Bluestein f64 n=1009" {
    try testPlanMatchesStateless(f64, 1009);
}
test "Plan matches stateless mixed f64 n=4410" {
    try testPlanMatchesStateless(f64, 4410);
}
test "Plan matches stateless radix-4 f32 n=256" {
    try testPlanMatchesStateless(f32, 256);
}
test "Plan handles size 1 and 2" {
    try testPlanMatchesStateless(f64, 1);
    try testPlanMatchesStateless(f64, 2);
}
