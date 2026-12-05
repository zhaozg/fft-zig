//! 可复用的实数 FFT Plan：缓存 N/2 打包复数 Plan 和帧/谱缓冲。
//!
//! 面向逐帧音频处理（例如 Mel 频谱）：调用方只提供帧和输出谱，Plan 内部
//! 复用所有缓冲区。和 `Plan` 一样，实例不可重入，多线程必须每线程独立创建。

const std = @import("std");
const fft_plan = @import("plan.zig");
const fft_r2c = @import("fft_r2c.zig");
const fft_utils = @import("utils.zig");
const batch_simd = @import("batch_simd.zig");

const Complex = std.math.Complex;

pub const Error = error{ InvalidSize, BufferSizeMismatch, OutOfMemory };

pub const SpectrumMode = enum { magnitude, power };

pub fn RealPlan(comptime T: type) type {
    return struct {
        const Self = @This();

        allocator: std.mem.Allocator,
        n: usize,
        bins: usize,
        even: bool,
        plan: fft_plan.Plan(T),
        frame: []T,
        packed_buf: []Complex(T),
        untangle_tw: []Complex(T),
        batch_plan: ?batch_simd.Batch4Plan(T) = null,
        batch_packed: []Complex(T) = &.{},

        /// 初始化固定长度 n 的实数 FFT Plan。n>=1。
        pub fn init(allocator: std.mem.Allocator, n: usize) Error!Self {
            if (n == 0) return error.InvalidSize;
            const even = n % 2 == 0;
            const m = if (even) n / 2 else n;
            const bins = n / 2 + 1;

            var plan = try fft_plan.Plan(T).init(allocator, m);
            errdefer plan.deinit();

            const frame = try allocator.alloc(T, n);
            errdefer allocator.free(frame);
            const packed_buf = try allocator.alloc(Complex(T), m);
            errdefer allocator.free(packed_buf);
            const untangle_tw: []Complex(T) = if (even)
                try allocator.alloc(Complex(T), m)
            else
                &.{};
            errdefer if (untangle_tw.len > 0) allocator.free(untangle_tw);
            if (even) {
                for (0..m) |k| {
                    const angle = -2.0 * std.math.pi * @as(f64, @floatFromInt(k)) / @as(f64, @floatFromInt(n));
                    untangle_tw[k] = .{ .re = @floatCast(@cos(angle)), .im = @floatCast(@sin(angle)) };
                }
            }

            return .{
                .allocator = allocator,
                .n = n,
                .bins = bins,
                .even = even,
                .plan = plan,
                .frame = frame,
                .packed_buf = packed_buf,
                .untangle_tw = untangle_tw,
            };
        }

        pub fn deinit(self: *Self) void {
            self.plan.deinit();
            self.allocator.free(self.frame);
            self.allocator.free(self.packed_buf);
            if (self.untangle_tw.len > 0) self.allocator.free(self.untangle_tw);
            if (self.batch_plan) |*bp| bp.deinit();
            if (self.batch_packed.len > 0) self.allocator.free(self.batch_packed);
            self.* = undefined;
        }

        fn fillFrame(self: *Self, input: []const T) Error!void {
            if (input.len > self.n) return error.InvalidSize;
            @memcpy(self.frame[0..input.len], input);
            @memset(self.frame[input.len..], @as(T, 0.0));
        }

        /// 一次处理 4 帧；偶数 n 且 n/2 是 4 的幂时走 4-lane SIMD。
        /// 首次调用会建立批量缓冲；之后每批零分配。
        pub fn powerSpectrumBatch(
            self: *Self,
            inputs: [4][]const T,
            out: []T,
            mode: SpectrumMode,
        ) Error!void {
            if (out.len < 4 * self.bins) return error.BufferSizeMismatch;

            if (!self.even or !fft_utils.isPowerOfFour(self.n / 2)) {
                for (0..4) |f| {
                    try self.powerSpectrum(inputs[f], out[f * self.bins .. (f + 1) * self.bins], mode);
                }
                return;
            }

            const m = self.n / 2;
            if (self.batch_plan == null) {
                var bp = try batch_simd.Batch4Plan(T).init(self.allocator, m);
                errdefer bp.deinit();
                const batch_buf = try self.allocator.alloc(Complex(T), 4 * m);
                errdefer self.allocator.free(batch_buf);
                self.batch_plan = bp;
                self.batch_packed = batch_buf;
            }

            for (0..4) |f| {
                const src = inputs[f];
                for (0..m) |k| {
                    const even_i = 2 * k;
                    const odd_i = even_i + 1;
                    self.batch_packed[f * m + k] = Complex(T){
                        .re = if (even_i < src.len) src[even_i] else @as(T, 0.0),
                        .im = if (odd_i < src.len) src[odd_i] else @as(T, 0.0),
                    };
                }
            }

            try self.batch_plan.?.transformLanes(self.batch_packed);
            if (mode == .power) {
                self.untangleBatch(out, true);
            } else {
                self.untangleBatch(out, false);
            }
        }

        fn storeBatch(
            comptime power: bool,
            out: []T,
            bins: usize,
            k: usize,
            r: @Vector(4, T),
            i: @Vector(4, T),
        ) void {
            const p = r * r + i * i;
            inline for (0..4) |f| {
                out[f * bins + k] = if (power) p[f] else @sqrt(p[f]);
            }
        }

        fn untangleBatch(self: *Self, out: []T, comptime power: bool) void {
            const L = @Vector(4, T);
            const m = self.n / 2;
            const re = self.batch_plan.?.re;
            const im = self.batch_plan.?.im;
            const zero: L = @splat(@as(T, 0.0));

            storeBatch(power, out, self.bins, 0, re[0] + im[0], zero);
            storeBatch(power, out, self.bins, m, re[0] - im[0], zero);

            const half: L = @splat(@as(T, 0.5));
            for (1..m) |k| {
                const a_r = re[k];
                const a_i = im[k];
                const b_r = re[m - k];
                const b_i = im[m - k];

                const e_r = (a_r + b_r) * half;
                const e_i = (a_i - b_i) * half;
                const d_r = (a_r - b_r) * half;
                const d_i = (a_i + b_i) * half;
                const o_r = d_i;
                const o_i = -d_r;

                const wr: L = @splat(self.untangle_tw[k].re);
                const wi: L = @splat(self.untangle_tw[k].im);
                const y_r = e_r + wr * o_r - wi * o_i;
                const y_i = e_i + wr * o_i + wi * o_r;
                storeBatch(power, out, self.bins, k, y_r, y_i);
            }
        }

        fn store(out: []T, k: usize, z: Complex(T), mode: SpectrumMode) void {
            const power = z.re * z.re + z.im * z.im;
            out[k] = if (mode == .magnitude) @sqrt(power) else power;
        }

        /// 计算实数帧的幅度/功率谱，输出 n/2+1 个 bin。
        /// 输入可短于 n（右侧补零），不能长于 n。对 400/512 这类无大素数余项的
        /// 长度，每帧不分配；其他长度仍可能走 Plan 的 Bluestein 回退。
        pub fn powerSpectrum(
            self: *Self,
            input: []const T,
            out: []T,
            mode: SpectrumMode,
        ) Error!void {
            if (out.len < self.bins) return error.BufferSizeMismatch;
            try self.fillFrame(input);

            if (self.even) {
                const m = self.n / 2;
                for (0..m) |k| {
                    self.packed_buf[k] = Complex(T){
                        .re = self.frame[2 * k],
                        .im = self.frame[2 * k + 1],
                    };
                }
                try self.plan.transform(self.packed_buf);
                if (mode == .power) {
                    fft_r2c.untangleEvenSpectrumTw(T, true, self.packed_buf, self.untangle_tw, out);
                } else {
                    fft_r2c.untangleEvenSpectrumTw(T, false, self.packed_buf, self.untangle_tw, out);
                }
            } else {
                for (0..self.n) |k| {
                    self.packed_buf[k] = Complex(T){ .re = self.frame[k], .im = @as(T, 0.0) };
                }
                try self.plan.transform(self.packed_buf);
                for (0..self.bins) |k| store(out, k, self.packed_buf[k], mode);
            }
        }
    };
}

const expect = std.testing.expect;
const expectApproxEqAbs = std.testing.expectApproxEqAbs;

fn testRealPlanGeneric(comptime T: type, n: usize) !void {
    const allocator = std.testing.allocator;
    const bins = n / 2 + 1;
    const input = try allocator.alloc(T, n);
    defer allocator.free(input);
    const padded = try allocator.alloc(T, n);
    defer allocator.free(padded);
    const out = try allocator.alloc(T, bins);
    defer allocator.free(out);
    const out_ref = try allocator.alloc(T, bins);
    defer allocator.free(out_ref);
    const interleaved = try allocator.alloc(T, 2 * bins);
    defer allocator.free(interleaved);

    var prng = std.Random.DefaultPrng.init(0x7EA1 + n);
    const random = prng.random();
    for (input) |*v| v.* = @floatCast(random.float(f64) * 2.0 - 1.0);
    @memset(padded, 0.0);

    var plan = try RealPlan(T).init(allocator, n);
    defer plan.deinit();

    // 完整帧 + magnitude
    try plan.powerSpectrum(input, out, .magnitude);
    try fft_r2c.fftR2C(T, allocator, input, interleaved, out_ref);
    const tol: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);
    const scale = tol * @as(T, @floatFromInt(n));
    for (0..bins) |k| {
        try expectApproxEqAbs(out_ref[k], out[k], scale);
    }

    // 短帧补零
    const short_len = if (n > 8) n - 7 else n;
    @memcpy(padded[0..short_len], input[0..short_len]);
    try plan.powerSpectrum(input[0..short_len], out, .magnitude);
    try fft_r2c.fftR2C(T, allocator, padded, interleaved, out_ref);
    for (0..bins) |k| {
        try expectApproxEqAbs(out_ref[k], out[k], scale);
    }

    // power = magnitude²
    try fft_r2c.fftR2C(T, allocator, input, interleaved, out_ref);
    try plan.powerSpectrum(input, out, .power);
    const rel: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);
    for (0..bins) |k| {
        const expected = out_ref[k] * out_ref[k];
        try expectApproxEqAbs(expected, out[k], @abs(expected) * rel + scale * scale);
    }
}

fn testRealPlanBatchGeneric(comptime T: type, n: usize) !void {
    const allocator = std.testing.allocator;
    const bins = n / 2 + 1;
    const frames = try allocator.alloc(T, 4 * n);
    defer allocator.free(frames);
    const out_batch = try allocator.alloc(T, 4 * bins);
    defer allocator.free(out_batch);
    const out_single = try allocator.alloc(T, bins);
    defer allocator.free(out_single);

    var prng = std.Random.DefaultPrng.init(0xB47C + n);
    const random = prng.random();
    for (frames) |*v| v.* = @floatCast(random.float(f64) * 2.0 - 1.0);

    var inputs: [4][]const T = undefined;
    for (0..4) |f| inputs[f] = frames[f * n .. (f + 1) * n];

    var rp = try RealPlan(T).init(allocator, n);
    defer rp.deinit();

    try rp.powerSpectrumBatch(inputs, out_batch, .magnitude);
    const tol: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);
    const scale = tol * @as(T, @floatFromInt(n));
    for (0..4) |f| {
        try rp.powerSpectrum(inputs[f], out_single, .magnitude);
        for (0..bins) |k| {
            try expectApproxEqAbs(out_single[k], out_batch[f * bins + k], scale);
        }
    }

    try rp.powerSpectrumBatch(inputs, out_batch, .power);
    const rel: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);
    for (0..4) |f| {
        try rp.powerSpectrum(inputs[f], out_single, .power);
        for (0..bins) |k| {
            const expected = out_single[k];
            try expectApproxEqAbs(expected, out_batch[f * bins + k], @abs(expected) * rel + scale * scale);
        }
    }
}

test "RealPlan batch matches single f32" {
    try testRealPlanBatchGeneric(f32, 400);
    try testRealPlanBatchGeneric(f32, 512);
}
test "RealPlan batch matches single f64" {
    try testRealPlanBatchGeneric(f64, 400);
    try testRealPlanBatchGeneric(f64, 512);
}

test "RealPlan matches fftR2C f32" {
    try testRealPlanGeneric(f32, 400);
    try testRealPlanGeneric(f32, 512);
}
test "RealPlan matches fftR2C f64" {
    try testRealPlanGeneric(f64, 400);
    try testRealPlanGeneric(f64, 512);
}
