const std = @import("std");

/// zbench 0.14.x 依赖 zig 0.17 的 std API（field_names / std.Io 等），
/// 因此基准测试步骤仅在 zig 0.17+ 下启用；zig 0.16 下跳过。
const is_zig_17 = @import("builtin").zig_version.minor >= 17;

fn getRunArgs(b: *std.Build) ?[]const []const u8 {
    if (@hasField(std.Build, "args")) {
        return b.args;
    } else {
        return b.option([]const []const u8, "args", "Arguments to pass to the executable");
    }
}

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});
    const run_args = getRunArgs(b);

    // 对外暴露的模块入口。下游用
    // `b.dependency("fft", .{}).module("fft")` 获取；不在此处绑定 target/optimize。
    _ = b.addModule("fft", .{
        .root_source_file = b.path("src/fft.zig"),
    });

    const lib_mod = b.createModule(.{
        .root_source_file = b.path("src/fft.zig"),
        .target = target,
        .optimize = optimize,
    });

    const exe_mod = b.createModule(.{
        .root_source_file = b.path("src/main.zig"),
        .target = target,
        .optimize = optimize,
    });
    exe_mod.addImport("fft", lib_mod);

    const lib = b.addLibrary(.{
        .linkage = .static,
        .name = "fft",
        .root_module = lib_mod,
    });
    b.installArtifact(lib);

    const exe = b.addExecutable(.{
        .name = "fft",
        .root_module = exe_mod,
    });
    b.installArtifact(exe);

    const run_cmd = b.addRunArtifact(exe);
    run_cmd.step.dependOn(b.getInstallStep());
    if (run_args) |args| run_cmd.addArgs(args);
    const run_step = b.step("run", "Run the app");
    run_step.dependOn(&run_cmd.step);

    // ============================================================
    // 示例
    // ============================================================

    const example_names = [_][]const u8{ "f32_example", "f64_example", "comparison" };
    const examples_step = b.step("examples", "Build all examples");
    for (example_names) |name| {
        const example_mod = b.createModule(.{
            .root_source_file = b.path(b.fmt("examples/{s}.zig", .{name})),
            .target = target,
            .optimize = optimize,
        });
        example_mod.addImport("fft", lib_mod);
        const example_exe = b.addExecutable(.{
            .name = name,
            .root_module = example_mod,
        });
        const install_example = b.addInstallArtifact(example_exe, .{});
        examples_step.dependOn(&install_example.step);
    }

    // ============================================================
    // 基准测试 (zbench) – 直接使用源码，不依赖其 build.zig 的模块
    // 仅 zig 0.17+ 启用（zbench 0.14.x 要求 zig 0.17）
    // ============================================================

    if (is_zig_17) {
        // zbench 是基准工具，不是库实现。lazyDependency 让普通依赖方
        // （`zig build` / `zig build test`）完全不下载 zbench；只有执行
        // `zig build bench` 时才会触发抓取并重新运行 build.zig。
        if (b.lazyDependency("zbench", .{
            .target = target,
            .optimize = optimize,
        })) |zbench_dep| {
            // 直接从依赖包中取 zbench 的根源文件
            const zbench_mod = b.createModule(.{
                .root_source_file = zbench_dep.path("src/zbench.zig"),
                .target = target,
                .optimize = optimize,
            });

            const bench_mod = b.createModule(.{
                .root_source_file = b.path("src/bench.zig"),
                .target = target,
                .optimize = optimize,
            });
            bench_mod.addImport("fft", lib_mod);
            bench_mod.addImport("zbench", zbench_mod);

            const bench_exe = b.addExecutable(.{
                .name = "bench",
                .root_module = bench_mod,
            });
            b.installArtifact(bench_exe);

            const bench_cmd = b.addRunArtifact(bench_exe);
            bench_cmd.step.dependOn(b.getInstallStep());

            // zig build bench -Dbench-size=1024 -Dbench-type=f64 -Dbench-dft=true
            if (b.option(usize, "bench-size", "Only benchmark this FFT size")) |size| {
                bench_cmd.addArg(b.fmt("--size={d}", .{size}));
            }
            if (b.option([]const u8, "bench-type", "Benchmark f32, f64, or all")) |float_type| {
                bench_cmd.addArg(b.fmt("--type={s}", .{float_type}));
            }
            if (b.option(bool, "bench-dft", "Include the DFT reference") orelse false) {
                bench_cmd.addArg("--with-dft");
            }
            const bench_step = b.step("bench", "Run FFT benchmarks using zbench");
            bench_step.dependOn(&bench_cmd.step);
        }
    }

    // ============================================================
    // 测试
    // ============================================================

    const tst_mod = b.createModule(.{
        .root_source_file = b.path("src/test.zig"),
        .target = target,
        .optimize = optimize,
    });
    tst_mod.addImport("fft", lib_mod);

    // 同一个 root module 只建一个 test step；过去建两个会把整套测试跑两遍。
    const unit_tests = b.addTest(.{ .root_module = tst_mod });
    const run_unit_tests = b.addRunArtifact(unit_tests);

    const test_step = b.step("test", "Run unit tests");
    test_step.dependOn(&run_unit_tests.step);
}
