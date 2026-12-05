//! f32 vs f64 性能对比示例
//!
//! 展示泛型 FFT 库中不同浮点类型的性能差异。
//! 注意：这是一个粗略示例，不是严谨基准；请用 `zig build bench` 测性能。
//!
//! 运行方式：zig build examples，然后执行 zig-out/bin/comparison

const std = @import("std");
const fft = @import("fft");

pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const allocator = std.heap.page_allocator;

    const test_sizes = [_]usize{ 256, 1024, 4096, 16384 };

    std.debug.print("f32 vs f64 性能对比（粗略示例）\n", .{});
    std.debug.print("================================\n\n", .{});

    for (test_sizes) |N| {
        const start_f32 = std.Io.Clock.now(.awake, io).toNanoseconds();
        try timeType(f32, io, allocator, N, 100);
        const end_f32 = std.Io.Clock.now(.awake, io).toNanoseconds();
        const elapsed_f32 = @as(f64, @floatFromInt(end_f32 - start_f32)) / 100.0 / 1e6;

        const start_f64 = std.Io.Clock.now(.awake, io).toNanoseconds();
        try timeType(f64, io, allocator, N, 100);
        const end_f64 = std.Io.Clock.now(.awake, io).toNanoseconds();
        const elapsed_f64 = @as(f64, @floatFromInt(end_f64 - start_f64)) / 100.0 / 1e6;

        const speedup = elapsed_f64 / elapsed_f32;
        std.debug.print("N={d:>5}:  f32={d:>7.2}ms  f64={d:>7.2}ms  f64/f32={d:.2}x\n", .{
            N, elapsed_f32, elapsed_f64, speedup,
        });
    }

    std.debug.print("\n结论：\n", .{});
    std.debug.print("  - f32 内存占用为 f64 的一半\n", .{});
    std.debug.print("  - f32/f64 的实际差距取决于尺寸和优化模式\n", .{});
    std.debug.print("  - 精度优先用 f64，内存/带宽优先用 f32\n", .{});
}

fn timeType(comptime T: type, io: std.Io, allocator: std.mem.Allocator, n: usize, iterations: usize) !void {
    const source = try allocator.alloc(std.math.Complex(T), n);
    defer allocator.free(source);
    const work = try allocator.alloc(std.math.Complex(T), n);
    defer allocator.free(work);

    for (0..n) |i| {
        const t = @as(T, @floatFromInt(i)) / @as(T, @floatFromInt(n));
        source[i] = .{
            .re = @sin(2.0 * std.math.pi * 7.0 * t) + 0.3 * @cos(2.0 * std.math.pi * 23.0 * t),
            .im = 0.0,
        };
    }

    for (0..iterations) |_| {
        @memcpy(work, source);
        try fft.fftInPlace(T, allocator, work);
        std.mem.doNotOptimizeAway(work[0].re);
    }
    _ = io;
}
