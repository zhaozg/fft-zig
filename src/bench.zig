//! FFT 基准测试工具 - 基于 zbench 0.14.x
//!
//! 每个 benchmark 使用独立的 context（尺寸、数据、模式），预分配和
//! 数据生成都在计时区外完成。计时区只包含 FFT 调用本身（in-place 模式
//! 保留一次 memcpy，用于恢复输入）。
//!
//! 用法:
//!   zig build bench -Doptimize=ReleaseFast
//!   zig build bench -Doptimize=ReleaseFast -- --size=1024 --type=f64
//!   zig build bench -Doptimize=ReleaseFast -- --with-dft --size=1024

const std = @import("std");
const fft = @import("fft.zig");
const zbench = @import("zbench");

const fft_version = "0.3.7";
const default_sizes = [_]usize{ 64, 256, 512, 1000, 1024, 1200, 2048, 4096, 8192, 16384 };

const BenchConfig = struct {
    /// 指定时只测这个尺寸；否则跑 default_sizes。
    size: ?usize = null,
    float_type: []const u8 = "all",
    test_inplace: bool = true,
    test_outofplace: bool = true,
    test_dft: bool = false,
};

const Mode = enum { inplace, outofplace, dft };

/// 一个 benchmark 的完整上下文；缓冲区在注册时准备好，`run` 不再分配输入。
fn Case(comptime T: type) type {
    return struct {
        const Self = @This();
        const Complex = std.math.Complex(T);

        n: usize = 0,
        mode: Mode = .inplace,
        real_input: []T = &.{},
        complex_input: []Complex = &.{},
        work: []Complex = &.{},
        output: []Complex = &.{},

        fn init(self: *Self, allocator: std.mem.Allocator, n: usize, mode: Mode) !void {
            self.n = n;
            self.mode = mode;
            var prng = std.Random.DefaultPrng.init(0x5EED + n);
            const random = prng.random();

            switch (mode) {
                .inplace => {
                    self.complex_input = try allocator.alloc(Complex, n);
                    self.work = try allocator.alloc(Complex, n);
                    for (self.complex_input) |*v| {
                        v.* = .{
                            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
                            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
                        };
                    }
                },
                .outofplace => {
                    self.real_input = try allocator.alloc(T, n);
                    self.output = try allocator.alloc(Complex, n);
                    for (self.real_input) |*v| {
                        v.* = @floatCast(random.float(f64) * 2.0 - 1.0);
                    }
                },
                .dft => {
                    self.complex_input = try allocator.alloc(Complex, n);
                    self.output = try allocator.alloc(Complex, n);
                    for (self.complex_input) |*v| {
                        v.* = .{
                            .re = @floatCast(random.float(f64) * 2.0 - 1.0),
                            .im = @floatCast(random.float(f64) * 2.0 - 1.0),
                        };
                    }
                },
            }
        }

        /// zbench 的计时入口。`allocator` 是 zbench 提供的（可追踪）分配器。
        pub fn run(self: *Self, allocator: std.mem.Allocator) void {
            switch (self.mode) {
                .inplace => {
                    // 计时区只多做一次恢复输入；不是数据生成。
                    @memcpy(self.work, self.complex_input);
                    fft.fftInPlace(T, allocator, self.work) catch @panic("FFT failed");
                    std.mem.doNotOptimizeAway(self.work[0].re);
                },
                .outofplace => {
                    fft.fft(T, allocator, self.real_input, self.output) catch @panic("FFT failed");
                    std.mem.doNotOptimizeAway(self.output[0].re);
                },
                .dft => {
                    fft.dft(T, self.complex_input, self.output);
                    std.mem.doNotOptimizeAway(self.output[0].re);
                },
            }
        }
    };
}

fn parseArgs(io: std.Io, args_vec: std.process.Args.Vector, allocator: std.mem.Allocator) !BenchConfig {
    var config = BenchConfig{};
    var args = try std.process.Args.Iterator.initAllocator(
        @as(std.process.Args, .{ .vector = args_vec }),
        allocator,
    );
    defer args.deinit();
    _ = args.next(); // 跳过程序名

    while (args.next()) |arg| {
        if (std.mem.startsWith(u8, arg, "--size=")) {
            config.size = try std.fmt.parseInt(usize, arg["--size=".len..], 10);
        } else if (std.mem.startsWith(u8, arg, "--type=")) {
            config.float_type = arg["--type=".len..];
        } else if (std.mem.eql(u8, arg, "--no-inplace")) {
            config.test_inplace = false;
        } else if (std.mem.eql(u8, arg, "--no-outofplace")) {
            config.test_outofplace = false;
        } else if (std.mem.eql(u8, arg, "--with-dft")) {
            config.test_dft = true;
        } else if (std.mem.eql(u8, arg, "--help") or std.mem.eql(u8, arg, "-h")) {
            printHelp(io);
            std.process.exit(0);
        } else {
            std.debug.print("[警告] 未知参数: {s}\n", .{arg});
        }
    }
    return config;
}

fn printHelp(io: std.Io) void {
    var buffer: [4096]u8 = undefined;
    var w = std.Io.File.stdout().writerStreaming(io, &buffer);
    const writer: *std.Io.Writer = &w.interface;
    writer.print(
        \\FFT 基准测试工具
        \\
        \\用法: zig build bench -Doptimize=ReleaseFast -- [选项]
        \\
        \\选项:
        \\  --size=N        只测这个尺寸（默认: 64,256,512,1000,1024,1200,2048,4096,8192,16384）
        \\  --type=T        f32、f64 或 all（默认: all）
        \\  --no-inplace    跳过 in-place FFT
        \\  --no-outofplace 跳过 out-of-place FFT
        \\  --with-dft      加入 DFT 参考（建议配合 --size 使用）
        \\  --help, -h      显示帮助
        \\
    , .{}) catch {};
    w.interface.flush() catch {};
}

fn addCase(
    comptime T: type,
    bench: *zbench.Benchmark,
    arena: std.mem.Allocator,
    n: usize,
    mode: Mode,
) !void {
    const Ctx = Case(T);
    const ctx = try arena.create(Ctx);
    try ctx.init(arena, n, mode);

    const prefix: []const u8 = switch (mode) {
        .inplace => "I",
        .outofplace => "O",
        .dft => "D",
    };
    const name = try std.fmt.allocPrint(arena, "{s} {s} {d}", .{ prefix, @typeName(T), n });
    const bytes: usize = switch (mode) {
        .inplace => n * @sizeOf(std.math.Complex(T)),
        .outofplace => n * (@sizeOf(T) + @sizeOf(std.math.Complex(T))),
        .dft => n * 2 * @sizeOf(std.math.Complex(T)),
    };

    switch (mode) {
        .dft => try bench.addParam(name, @as(*const Ctx, ctx), .{
            .iterations = 3,
            .max_iterations = 10,
            .bytes_per_run = bytes,
            .items_per_run = n,
        }),
        else => try bench.addParam(name, @as(*const Ctx, ctx), .{
            .bytes_per_run = bytes,
            .items_per_run = n,
        }),
    }
}

fn registerBenchmarks(
    bench: *zbench.Benchmark,
    arena: std.mem.Allocator,
    config: BenchConfig,
) !void {
    const test_f64 = std.mem.eql(u8, config.float_type, "f64") or std.mem.eql(u8, config.float_type, "all");
    const test_f32 = std.mem.eql(u8, config.float_type, "f32") or std.mem.eql(u8, config.float_type, "all");
    if (!test_f64 and !test_f32) return error.InvalidFloatType;

    const sizes: []const usize = if (config.size) |s| &[_]usize{s} else &default_sizes;

    for (sizes) |n| {
        if (test_f64) {
            if (config.test_inplace) try addCase(f64, bench, arena, n, .inplace);
            if (config.test_outofplace) try addCase(f64, bench, arena, n, .outofplace);
        }
        if (test_f32) {
            if (config.test_inplace) try addCase(f32, bench, arena, n, .inplace);
            if (config.test_outofplace) try addCase(f32, bench, arena, n, .outofplace);
        }
    }

    if (config.test_dft) {
        const dft_size = config.size orelse 1024;
        if (test_f64) try addCase(f64, bench, arena, dft_size, .dft);
    }
}

fn printMetrics(io: std.Io, file: std.Io.File, result: zbench.Result) void {
    const n = result.items_per_run orelse return;
    const timings = result.readings.timings_ns;
    if (timings.len == 0) return;

    var total: u64 = 0;
    for (timings) |t| total += t;
    const mean_ns = @as(f64, @floatFromInt(total)) / @as(f64, @floatFromInt(timings.len));
    if (mean_ns <= 0.0) return;

    const n_f = @as(f64, @floatFromInt(n));
    const msamples = n_f / mean_ns * 1000.0;
    const is_dft = std.mem.startsWith(u8, result.name, "D ");
    const flops = if (is_dft) 8.0 * n_f * n_f else 5.0 * n_f * @log2(n_f);
    const mflops = flops / mean_ns * 1000.0;

    var buffer: [256]u8 = undefined;
    var w = file.writerStreaming(io, &buffer);
    w.interface.print("             -> {d:.2} ns/op, {d:.3} MSamples/s, {d:.1} MFLOP/s\n", .{
        mean_ns, msamples, mflops,
    }) catch {};
    w.interface.flush() catch {};
}

pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const stdout: std.Io.File = .stdout();
    var stdout_w = stdout.writerStreaming(io, &.{});
    const writer: *std.Io.Writer = &stdout_w.interface;

    const config = try parseArgs(io, init.minimal.args.vector, init.gpa);

    const now_ts = std.Io.Timestamp.now(io, .real);
    const epoch_seconds: i64 = @intCast(@divTrunc(now_ts.nanoseconds, @as(i96, @intCast(std.time.ns_per_s))));
    const epoch_day = std.time.epoch.EpochSeconds{ .secs = @intCast(epoch_seconds) };
    const year_and_day = epoch_day.getEpochDay().calculateYearDay();
    const month_and_day = year_and_day.calculateMonthDay();
    const day_seconds = epoch_day.getDaySeconds();

    const sysinfo = zbench.getSystemInfo() catch |err| blk: {
        writer.print("[警告] 无法获取系统信息: {}\n", .{err}) catch {};
        break :blk null;
    };

    const mode_str = switch (@import("builtin").mode) {
        .Debug => "Debug",
        .ReleaseSafe => "ReleaseSafe",
        .ReleaseFast => "ReleaseFast",
        .ReleaseSmall => "ReleaseSmall",
    };

    writer.print(
        \\╔══════════════════════════════════════════╗
        \\║      FFT 基准测试工具 (zbench 0.14)      ║
        \\╚══════════════════════════════════════════╝
        \\ I: In-Place   O: Out-of-Place   D: DFT reference
        \\
        \\测试时间: {d:0>4}-{d:0>2}-{d:0>2} {d:0>2}:{d:0>2}:{d:0>2}
        \\优化模式: {s}
        \\FFT 版本: {s}
        \\
        \\配置:
        \\  FFT 大小: {s}
        \\  浮点类型: {s}
        \\  In-Place: {s}
        \\  Out-of-Place: {s}
        \\  DFT 参考: {s}
        \\
    , .{
        year_and_day.year,
        month_and_day.month.numeric(),
        month_and_day.day_index + 1,
        day_seconds.getHoursIntoDay(),
        day_seconds.getMinutesIntoHour(),
        day_seconds.getSecondsIntoMinute(),
        mode_str,
        fft_version,
        if (config.size) |s| try std.fmt.allocPrint(init.gpa, "{d}", .{s}) else "default list",
        config.float_type,
        if (config.test_inplace) "yes" else "no",
        if (config.test_outofplace) "yes" else "no",
        if (config.test_dft) "yes" else "no",
    }) catch {};

    if (sysinfo) |info| {
        writer.print(
            \\
            \\系统信息:
            \\  操作系统: {s}
            \\  CPU:      {s}
            \\  核心数:   {d}
            \\  内存:     {Bi:.3}
            \\
        , .{ info.platform, info.cpu, info.cpu_cores, info.memory_total }) catch {};
    }

    var arena = std.heap.ArenaAllocator.init(init.gpa);
    defer arena.deinit();

    var bench = zbench.Benchmark.init(init.gpa, .{});
    defer bench.deinit();

    try registerBenchmarks(&bench, arena.allocator(), config);
    try writer.print("共 {d} 个基准测试\n\n", .{bench.benchmarks.items.len});

    try zbench.prettyPrintHeader(io, stdout, bench.max_name_len);

    var iterator = try bench.iterator();
    while (try iterator.next(io)) |step| switch (step) {
        .progress => {},
        .result => |result| {
            defer result.deinit();
            try result.prettyPrint(io, stdout, bench.max_name_len);
            printMetrics(io, stdout, result);
        },
    };

    try writer.print("\n基准测试完成！\n", .{});
}
