//! 2D FFT、频谱搬移和常用窗函数。

const std = @import("std");
const fft_utils = @import("utils.zig");
const fft_plan = @import("plan.zig");

const Complex = std.math.Complex;

pub const Error = error{ InvalidSize, OutOfMemory };

/// 对称窗（分母 n-1，与 NumPy/MATLAB 默认一致）。
pub const Window = enum { rectangular, hann, hamming, blackman };

pub fn window(comptime T: type, kind: Window, out: []T) void {
    const n = out.len;
    if (n == 0) return;
    if (n == 1) {
        out[0] = @as(T, 1.0);
        return;
    }
    if (kind == .rectangular) {
        @memset(out, @as(T, 1.0));
        return;
    }

    const denom: f64 = @floatFromInt(n - 1);
    for (0..n) |i| {
        const x: f64 = 2.0 * std.math.pi * @as(f64, @floatFromInt(i)) / denom;
        const value: f64 = switch (kind) {
            .rectangular => 1.0,
            .hann => 0.5 - 0.5 * @cos(x),
            .hamming => 0.54 - 0.46 * @cos(x),
            .blackman => 0.42 - 0.5 * @cos(x) + 0.08 * @cos(2.0 * x),
        };
        out[i] = @floatCast(value);
    }
}

fn rotateLeft(comptime T: type, items: []T, amount: usize) void {
    if (items.len <= 1) return;
    const k = amount % items.len;
    if (k == 0) return;
    std.mem.reverse(T, items[0..k]);
    std.mem.reverse(T, items[k..]);
    std.mem.reverse(T, items);
}

/// 一维 fftshift：把零频移到中心（等价于左移 N/2）。
pub fn fftShift(comptime T: type, items: []T) void {
    rotateLeft(T, items, items.len / 2);
}

/// 一维 ifftshift：fftShift 的逆。
pub fn ifftShift(comptime T: type, items: []T) void {
    rotateLeft(T, items, items.len - items.len / 2);
}

fn shiftRows(comptime T: type, data: []Complex(T), rows: usize, cols: usize, left: bool) void {
    const amount = if (left) cols / 2 else cols - cols / 2;
    for (0..rows) |r| rotateLeft(Complex(T), data[r * cols .. (r + 1) * cols], amount);
}

/// 二维 fftshift：两个轴都左移 N/2。
pub fn fftShift2d(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), rows: usize, cols: usize) Error!void {
    if (rows == 0 or cols == 0 or data.len != rows * cols) return error.InvalidSize;
    shiftRows(T, data, rows, cols, true);

    const column = try allocator.alloc(Complex(T), rows);
    defer allocator.free(column);
    for (0..cols) |c| {
        for (0..rows) |r| column[r] = data[r * cols + c];
        rotateLeft(Complex(T), column, rows / 2);
        for (0..rows) |r| data[r * cols + c] = column[r];
    }
}

/// 二维 ifftshift：两个轴都做 ifftshift。
pub fn ifftShift2d(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), rows: usize, cols: usize) Error!void {
    if (rows == 0 or cols == 0 or data.len != rows * cols) return error.InvalidSize;
    shiftRows(T, data, rows, cols, false);

    const column = try allocator.alloc(Complex(T), rows);
    defer allocator.free(column);
    for (0..cols) |c| {
        for (0..rows) |r| column[r] = data[r * cols + c];
        rotateLeft(Complex(T), column, rows - rows / 2);
        for (0..rows) |r| data[r * cols + c] = column[r];
    }
}

/// 原地二维复数 FFT。data 按行优先排列，rows×cols。
pub fn fft2d(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), rows: usize, cols: usize) Error!void {
    if (rows == 0 or cols == 0 or data.len != rows * cols) return error.InvalidSize;

    var row_plan = try fft_plan.Plan(T).init(allocator, cols);
    defer row_plan.deinit();
    var col_plan = try fft_plan.Plan(T).init(allocator, rows);
    defer col_plan.deinit();

    for (0..rows) |r| {
        try row_plan.transform(data[r * cols .. (r + 1) * cols]);
    }

    const column = try allocator.alloc(Complex(T), rows);
    defer allocator.free(column);
    for (0..cols) |c| {
        for (0..rows) |r| column[r] = data[r * cols + c];
        try col_plan.transform(column);
        for (0..rows) |r| data[r * cols + c] = column[r];
    }
}

/// 原地二维逆 FFT：conj → fft2d → conj / (rows*cols)。
pub fn ifft2d(comptime T: type, allocator: std.mem.Allocator, data: []Complex(T), rows: usize, cols: usize) Error!void {
    if (rows == 0 or cols == 0 or data.len != rows * cols) return error.InvalidSize;

    for (data) |*v| v.im = -v.im;
    try fft2d(T, allocator, data, rows, cols);
    const scale = @as(T, 1.0) / @as(T, @floatFromInt(rows * cols));
    for (data) |*v| {
        v.re *= scale;
        v.im = -v.im * scale;
    }
}

const expect = std.testing.expect;
const expectApproxEqAbs = std.testing.expectApproxEqAbs;

fn test2dVsDftGeneric(comptime T: type, rows: usize, cols: usize) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-4) else @as(T, 1e-10);

    const data = try allocator.alloc(Complex(T), rows * cols);
    defer allocator.free(data);
    const reference = try allocator.alloc(Complex(T), rows * cols);
    defer allocator.free(reference);

    var prng = std.Random.DefaultPrng.init(0x2D2D + rows * cols);
    const random = prng.random();
    for (0..rows * cols) |i| {
        const v = Complex(T){
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
        data[i] = v;
        reference[i] = v;
    }

    try fft2d(T, allocator, data, rows, cols);

    for (0..rows) |kr| {
        for (0..cols) |kc| {
            var re: f64 = 0.0;
            var im: f64 = 0.0;
            for (0..rows) |r| {
                for (0..cols) |c| {
                    const angle = -2.0 * std.math.pi *
                        (@as(f64, @floatFromInt(kr)) * @as(f64, @floatFromInt(r)) / @as(f64, @floatFromInt(rows)) +
                            @as(f64, @floatFromInt(kc)) * @as(f64, @floatFromInt(c)) / @as(f64, @floatFromInt(cols)));
                    const cw = @cos(angle);
                    const sw = @sin(angle);
                    const v = reference[r * cols + c];
                    re += @as(f64, v.re) * cw - @as(f64, v.im) * sw;
                    im += @as(f64, v.re) * sw + @as(f64, v.im) * cw;
                }
            }
            const scale = @as(f64, tolerance) * @as(f64, @floatFromInt(rows * cols));
            try expectApproxEqAbs(re, @as(f64, data[kr * cols + kc].re), scale);
            try expectApproxEqAbs(im, @as(f64, data[kr * cols + kc].im), scale);
        }
    }
}

test "fft2d matches direct 2D DFT f64 4x4" {
    try test2dVsDftGeneric(f64, 4, 4);
}
test "fft2d matches direct 2D DFT f32 4x8" {
    try test2dVsDftGeneric(f32, 4, 8);
}
test "fft2d matches direct 2D DFT f64 3x5" {
    try test2dVsDftGeneric(f64, 3, 5);
}

fn test2dRoundTripGeneric(comptime T: type, rows: usize, cols: usize) !void {
    const allocator = std.testing.allocator;
    const tolerance: T = if (T == f32) @as(T, 1e-5) else @as(T, 1e-11);

    const data = try allocator.alloc(Complex(T), rows * cols);
    defer allocator.free(data);
    const original = try allocator.alloc(Complex(T), rows * cols);
    defer allocator.free(original);

    var prng = std.Random.DefaultPrng.init(0x5151 + rows * cols);
    const random = prng.random();
    for (0..rows * cols) |i| {
        data[i] = .{
            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
        };
        original[i] = data[i];
    }

    try fft2d(T, allocator, data, rows, cols);
    try ifft2d(T, allocator, data, rows, cols);

    const scale = tolerance * @as(T, @floatFromInt(rows * cols));
    for (0..rows * cols) |i| {
        try expectApproxEqAbs(original[i].re, data[i].re, scale);
        try expectApproxEqAbs(original[i].im, data[i].im, scale);
    }
}

test "fft2d/ifft2d round trip f64" {
    try test2dRoundTripGeneric(f64, 4, 8);
}
test "fft2d/ifft2d round trip f32" {
    try test2dRoundTripGeneric(f32, 8, 4);
}
test "fft2d/ifft2d round trip f64 3x5" {
    try test2dRoundTripGeneric(f64, 3, 5);
}

test "fftShift and ifftShift are inverses" {
    var even = [_]Complex(f64){
        .{ .re = 0, .im = 0 }, .{ .re = 1, .im = 0 },
        .{ .re = 2, .im = 0 }, .{ .re = 3, .im = 0 },
    };
    fftShift(std.math.Complex(f64), &even);
    try expect(even[0].re == 2 and even[1].re == 3 and even[2].re == 0 and even[3].re == 1);
    ifftShift(std.math.Complex(f64), &even);
    try expect(even[0].re == 0 and even[1].re == 1 and even[2].re == 2 and even[3].re == 3);

    var odd = [_]f32{ 0, 1, 2, 3, 4 };
    fftShift(f32, &odd);
    ifftShift(f32, &odd);
    for (0..odd.len) |i| try expect(odd[i] == @as(f32, @floatFromInt(i)));
}

test "fftShift2d moves quadrants" {
    const allocator = std.testing.allocator;
    var data = [_]Complex(f64){
        .{ .re = 0, .im = 0 }, .{ .re = 1, .im = 0 },
        .{ .re = 2, .im = 0 }, .{ .re = 3, .im = 0 },
        .{ .re = 4, .im = 0 }, .{ .re = 5, .im = 0 },
        .{ .re = 6, .im = 0 }, .{ .re = 7, .im = 0 },
    };
    // 2×4 行优先
    try fftShift2d(f64, allocator, &data, 2, 4);
    try ifftShift2d(f64, allocator, &data, 2, 4);
    for (0..data.len) |i| try expect(data[i].re == @as(f64, @floatFromInt(i)));
}

test "window endpoints and symmetry" {
    var hann: [5]f64 = undefined;
    window(f64, .hann, &hann);
    try expectApproxEqAbs(hann[0], 0.0, 1e-12);
    try expectApproxEqAbs(hann[4], 0.0, 1e-12);
    try expectApproxEqAbs(hann[1], hann[3], 1e-12);

    var rect: [3]f32 = undefined;
    window(f32, .rectangular, &rect);
    for (rect) |v| try expect(v == 1.0);
}
