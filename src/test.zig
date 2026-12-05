const std = @import("std");
const fft = @import("fft.zig");

const expect = std.testing.expect;

fn testLargeFftGeneric(comptime T: type) !void {
    const allocator = std.testing.allocator;

    const test_sizes = [_]usize{ 256, 1024, 4096 };
    for (test_sizes) |size| {
        const input = try allocator.alloc(std.math.Complex(T), size);
        defer allocator.free(input);

        for (0..size) |i| {
            const t = @as(T, @floatFromInt(i)) / @as(T, @floatFromInt(size));
            input[i] = std.math.Complex(T){ .re = @sin(2.0 * std.math.pi * @as(T, 7.0) * t) + @as(T, 0.3) * @cos(2.0 * std.math.pi * @as(T, 23.0) * t), .im = @as(T, 0.0) };
        }

        const data = try allocator.dupe(std.math.Complex(T), input);
        defer allocator.free(data);

        try fft.fftInPlace(T, allocator, data);

        // 7 号频段应当是主峰（23 号谐波幅度只有 0.3）。
        var max_magnitude: T = @as(T, 0.0);
        var peak_freq: usize = 0;
        for (1..size / 2) |i| {
            const magnitude = @sqrt(data[i].re * data[i].re + data[i].im * data[i].im);
            if (magnitude > max_magnitude) {
                max_magnitude = magnitude;
                peak_freq = i;
            }
        }
        try expect(peak_freq >= 5 and peak_freq <= 9);
    }
}

test "FFT large sizes f32" {
    try testLargeFftGeneric(f32);
}
test "FFT large sizes f64" {
    try testLargeFftGeneric(f64);
}

test {
    _ = @import("fft/base.zig");
    _ = @import("fft/fft_r2c.zig");
    _ = @import("fft/ifft.zig");
    _ = @import("fft/utils.zig");
    _ = @import("fft/fft_mixed.zig");
    _ = @import("fft/fft_radix2.zig");
    _ = @import("fft/fft_parallel.zig");
    _ = @import("fft/fft_radix4.zig");
    _ = @import("fft/real_plan.zig");
    _ = @import("fft/batch_simd.zig");
    _ = @import("fft/fft_radix2split.zig");
    _ = @import("fft/plan.zig");
    _ = @import("fft/dsp.zig");
    _ = @import("fft/validation.zig");
    _ = @import("fft/edge_cases.zig");
    _ = @import("fft/property_tests.zig");
    _ = @import("main.zig");
}
