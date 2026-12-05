// filepath: src/main.zig
const std = @import("std");
const fft = @import("fft.zig");

/// CLI 单次分析允许的最大比特数。限制来自内存：
/// 采样本身是 Complex(f32)，Bluestein 路径还需要约 3 倍 m 的临时空间。
const MAX_BITS: usize = 1 << 21;

const SpectrumResult = struct {
    p_value: f64,
    max_magnitude: f64,
    max_bin: usize,
    total_power: f64,
    below_threshold: usize,
    threshold: f64,
};

/// 把 1 个字节按 LSB-first 展开成 ±1 复数样本。
fn fillByteSamples(comptime T: type, byte: u8, out: []std.math.Complex(T), bit_offset: usize) void {
    for (0..8) |i| {
        const idx = bit_offset + i;
        if (idx >= out.len) break;
        const bit = (byte >> @as(u3, @intCast(i))) & 1;
        out[idx] = std.math.Complex(T){
            .re = if (bit == 1) @as(T, 1.0) else @as(T, -1.0),
            .im = @as(T, 0.0),
        };
    }
}

/// 从 reader 顺序读取 `byte_count` 个字节，填满 out 的前 byte_count*8 个样本。
fn readSamples(comptime T: type, reader: *std.Io.Reader, byte_count: usize, out: []std.math.Complex(T)) !void {
    std.debug.assert(out.len >= byte_count * 8);
    var i: usize = 0;
    while (i < byte_count) : (i += 1) {
        // takeByte 会推进读取位置；peekByte 不会。
        const byte = try reader.takeByte();
        fillByteSamples(T, byte, out, i * 8);
    }
}

/// 对被 fftInPlace 变换后的频谱做 GMT0005 离散傅里叶检验。
fn analyzeSpectrum(comptime T: type, allocator: std.mem.Allocator, samples: []std.math.Complex(T)) !SpectrumResult {
    const n = samples.len;
    if (n < 4) return error.InvalidSize;

    try fft.fftInPlace(T, allocator, samples);

    const out_len = n / 2 + 1;
    const threshold = @sqrt(@log(1.0 / 0.05) * @as(f64, @floatFromInt(n)));

    var below_threshold: usize = 0;
    var max_magnitude: f64 = 0.0;
    var max_bin: usize = 0;
    var total_power: f64 = 0.0;

    for (0..n) |k| {
        const re: f64 = @floatCast(samples[k].re);
        const im: f64 = @floatCast(samples[k].im);
        const magnitude = @sqrt(re * re + im * im);
        total_power += magnitude * magnitude;

        if (k < out_len) {
            if (magnitude > max_magnitude) {
                max_magnitude = magnitude;
                max_bin = k;
            }
            // DC 和 Nyquist 不参与峰计数。
            if (k >= 1 and k < n / 2 and magnitude < threshold) {
                below_threshold += 1;
            }
        }
    }

    const bins: f64 = @floatFromInt(n / 2);
    const expected = 0.95 * bins;
    const variance = bins * 0.95 * 0.05;
    const d = (@as(f64, @floatFromInt(below_threshold)) - expected) / @sqrt(variance);
    const p_value = erfc(@abs(d) / @sqrt(2.0));

    return .{
        .p_value = p_value,
        .max_magnitude = max_magnitude,
        .max_bin = max_bin,
        .total_power = total_power,
        .below_threshold = below_threshold,
        .threshold = threshold,
    };
}

// 数学辅助函数
fn erfc(x: f64) f64 {
    // 互补误差函数的近似实现
    const a1: f64 = 0.254829592;
    const a2: f64 = -0.284496736;
    const a3: f64 = 1.421413741;
    const a4: f64 = -1.453152027;
    const a5: f64 = 1.061405429;
    const p: f64 = 0.3275911;

    const sign: f64 = if (x < 0) -1.0 else 1.0;
    const abs_x = @abs(x);

    const t = 1.0 / (1.0 + p * abs_x);
    const y = 1.0 - (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t * @exp(-abs_x * abs_x);

    return if (sign > 0) y else 2.0 - y;
}

pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const allocator = std.heap.page_allocator;
    var args = try std.process.Args.Iterator.initAllocator(init.minimal.args, allocator);
    defer args.deinit();
    _ = args.next(); // 跳过程序名

    const filename = args.next() orelse {
        std.debug.print("用法: fft <input_file> [读取字节数]\n", .{});
        std.debug.print("功能: 对二进制文件做 GMT0005/NIST STS 离散傅里叶检验与频谱分析\n", .{});
        std.debug.print("说明: 比特按 LSB-first 映射为 ±1；默认读取整个文件，最多 {d} 比特\n", .{MAX_BITS});
        return error.InvalidArgs;
    };

    var file = try std.Io.Dir.cwd().openFile(io, filename, .{});
    defer file.close(io);

    const file_size = try file.length(io);
    const requested: usize = if (args.next()) |p| blk: {
        const value = std.fmt.parseInt(usize, p, 10) catch {
            std.debug.print("参数无效，必须为字节数: {s}\n", .{p});
            return error.InvalidArgs;
        };
        break :blk value;
    } else file_size;

    if (requested == 0) {
        std.debug.print("输入为空，无法做频谱检验\n", .{});
        return error.InvalidArgs;
    }
    if (requested > file_size) {
        std.debug.print("请求读取 {d} 字节，但文件只有 {d} 字节\n", .{ requested, file_size });
        return error.InvalidArgs;
    }
    if (requested > MAX_BITS / 8) {
        std.debug.print(
            "输入过大: {d} 字节，单次分析上限 {d} 比特（{d} 字节）；请用第二个参数指定较小的读取字节数\n",
            .{ requested, MAX_BITS, MAX_BITS / 8 },
        );
        return error.InvalidArgs;
    }

    const nbits = requested * 8;
    const samples = try allocator.alloc(std.math.Complex(f32), nbits);
    defer allocator.free(samples);

    var buffer: [4096]u8 = undefined;
    var filereader = file.reader(io, &buffer);
    const reader: *std.Io.Reader = &filereader.interface;

    try readSamples(f32, reader, requested, samples);

    std.debug.print("读取完成: {d} 字节, {d} 比特\n", .{ requested, nbits });

    std.debug.print("\n=== GMT0005 离散傅里叶检验 ===\n", .{});
    const result = try analyzeSpectrum(f32, allocator, samples);

    std.debug.print("阈值: {d:.6}\n", .{result.threshold});
    std.debug.print("低于阈值的峰: {d}\n", .{result.below_threshold});
    std.debug.print("离散傅里叶检验 P值: {d:.6}\n", .{result.p_value});

    const threshold: f64 = 0.01; // 显著性水平
    if (result.p_value >= threshold) {
        std.debug.print("检验结果: ✓ 通过 (P值 >= {d:.2})\n", .{threshold});
    } else {
        std.debug.print("检验结果: ✗ 未通过 (P值 < {d:.2})\n", .{threshold});
    }

    std.debug.print("\n=== FFT频谱分析 ===\n", .{});
    const out_len = nbits / 2 + 1;
    std.debug.print("\n前10个频率分量幅值:\n", .{});
    for (0..@min(10, out_len)) |i| {
        const re: f64 = @floatCast(samples[i].re);
        const im: f64 = @floatCast(samples[i].im);
        std.debug.print("  频率 {d}: {d:.6}\n", .{ i, @sqrt(re * re + im * im) });
    }

    std.debug.print("\n频谱统计:\n", .{});
    std.debug.print("  总功率: {d:.2}\n", .{result.total_power});
    std.debug.print("  最大幅值: {d:.6} (频率索引 {d})\n", .{ result.max_magnitude, result.max_bin });
    std.debug.print("  平均功率: {d:.6}\n", .{result.total_power / @as(f64, @floatFromInt(out_len))});
}

const expect = std.testing.expect;

test "bit mapping is LSB-first" {
    var out: [8]std.math.Complex(f32) = undefined;
    // bit0 和 bit7 为 1，其余为 0。
    fillByteSamples(f32, 0b1000_0001, &out, 0);
    try expect(out[0].re == 1.0);
    for (1..7) |i| try expect(out[i].re == -1.0);
    try expect(out[7].re == 1.0);
    for (&out) |v| try expect(v.im == 0.0);
}

test "bit mapping respects output bounds and offset" {
    var out: [3]std.math.Complex(f64) = undefined;
    fillByteSamples(f64, 0b0000_0101, &out, 1);
    // bit0=1, bit1=0, bit2=1；从 offset 1 开始只写前两个。
    try expect(out[1].re == 1.0);
    try expect(out[2].re == -1.0);
}

test "readSamples consumes every byte" {
    const bytes = [_]u8{ 0b0000_0001, 0b0000_0010 };
    var reader = std.Io.Reader.fixed(&bytes);
    var out: [16]std.math.Complex(f32) = undefined;

    try readSamples(f32, &reader, bytes.len, &out);

    try expect(out[0].re == 1.0);
    for (1..8) |i| try expect(out[i].re == -1.0);
    // 第二个字节的 bit0=0、bit1=1。若仍用 peekByte，这里会重复首字节。
    try expect(out[8].re == -1.0);
    try expect(out[9].re == 1.0);
}
