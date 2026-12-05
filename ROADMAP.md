# ROADMAP

本文件取代原 `MIGRATION.md`：v1.x → v2.x 的迁移信息保留在「已完成的迁移」一节，后续计划按优先级列在后面。

## 定位

fft-zig 是 Zig 的纯依赖 FFT 模块，编译期泛型 `f32`/`f64`，支持 2/4 的幂、任意长度（Bluestein）和原地复数变换。仓库里的 `fft` 可执行文件是一个 GMT0005/NIST STS 频谱检验工具，也是这个库的第一个真实用户。

排序原则：正确性和内存安全优先于性能，性能优先于功能扩张。

## 0.1.3 基线（P0 修复前，2026-12）

- Zig 0.16.0 / 0.17.1；`zig build`、`zig build test`（当时 82 个测试）通过，`zig fmt` 干净。
- 算法：Radix-2、Radix-4、n≤256 的朴素 DFT、非 2/4 幂的 O(n²) DFT（<1024）与 Bluestein（≥1024）。
- 公开 API：`fft`、`fftInPlace`、`fftR2C`、`dft`、`fft_f64`/`fft_f32`、`fftInPlace_f64`/`fftInPlace_f32`、`Complex`（f64 别名）、`Plan`。

已确认的缺陷（2026-12，Zig 0.17.1，ReleaseFast，macOS）：

| 问题 | 现象 | 0.2.0 状态 |
|---|---|---|
| `fft()` 输出未初始化 | 输入 N 点时只有前 N/2+1 个谱线被写入，其余按 `output.len` 被拷贝；对全谱求功率会得到 inf/NaN | 已修（P0-1） |
| IFFT 受限 | 非 2/4 幂返回 `InvalidSize`，且 `fft.zig` 未导出 | 已修（P0-2） |
| 小尺寸 DFT 悬崖 | `fft()` 64/128/256 点约 36/97/342 µs，512 点反而 26 µs | 待办（P1-2） |
| Radix-4 慢于 Radix-2 | 1024 点 33.5 µs vs 19 µs（ReleaseFast），与 README 声称相反 | 待办（P1-1） |
| f32 Bluestein 精度 | 65537 点纯音峰值误差 0.63，最大泄漏为 N 的 5.1e-4 | 已修（P0-3） |
| 基准失效 | 所有尺寸共用同一全局上下文，实际都按 1024 点计时 | 已修（P2-1） |
| CLI 读取 | `peekByte()` 不前进，整个输入是首字节重复 | 已修（P0-4） |

P0 完成后：94/94 测试通过（Zig 0.16.0 与 0.17.1，Debug 与 ReleaseFast），新增测试覆盖输出契约、任意长度 IFFT、Bluestein f32 精度和 CLI 读取。

## 已完成的迁移：v1.x（硬编码 f64）→ v2.x（泛型）

### API 变化

旧：

```zig
pub fn fft(allocator: std.mem.Allocator, input: []const f64, output: []Complex) !void
pub fn fftInPlace(allocator: std.mem.Allocator, data: []Complex) !void
```

新：

```zig
pub fn fft(comptime T: type, allocator: std.mem.Allocator, input: []const T, output: []std.math.Complex(T)) !void
pub fn fftInPlace(comptime T: type, allocator: std.mem.Allocator, data: []std.math.Complex(T)) !void
```

调用方在第一个参数写 `f64` 或 `f32`，其余不变。

### 类型对照

| 旧 | 新 |
|---|---|
| `Complex` | `std.math.Complex(T)`；`fft.Complex` 仍存在，固定为 `std.math.Complex(f64)` |
| `VectorF64` | `@Vector(4, T)` |
| `VectorF64x8` | `@Vector(8, T)` |
| `VectorComplex` | 自定义结构体 |

### 迁移步骤

1. 在 `fft`、`fftInPlace`、`fftR2C` 的第一个参数位置补类型。
2. 把 `[]Complex` 改为 `[]std.math.Complex(T)`。
3. 输入从 `[]const f64` 改为 `[]const T`。

### 兼容别名

```zig
try fft.fft_f64(allocator, input, output);        // fft(f64, ...)
try fft.fft_f32(allocator, input, output);        // fft(f32, ...)
try fft.fftInPlace_f64(allocator, data);          // fftInPlace(f64, ...)
try fft.fftInPlace_f32(allocator, data);          // fftInPlace(f32, ...)
try fft.fftR2C(f64, allocator, input, out, mag);  // fftR2C 只有泛型形式
```

旧文档里的 `fftR2C_f64` 并不存在，不要按那个写。

### f32 的取舍

f32 每个复数 8 字节，f64 16 字节；f32 通常更快，大尺寸 Bluestein 的相位精度已在 P0-3 修复，但精度敏感场景仍建议用 f64。

### FAQ

- f32 与 f64 可以在同一程序里混用，泛型在编译期实例化。
- `fft.Complex` 固定是 f64；要泛型请直接写 `std.math.Complex(T)`。
- 迁移不会因为泛型本身变慢；实际差异以 ReleaseFast 基准为准（见 BenchLog.txt）。
- 迁移后用 `zig build test` 验证；测试同时覆盖 f32/f64。

## 路线图

### P0 — 0.2.0：正确性与 API 安全

- [x] **P0-1 修 `fft()` 的输出契约**。输出长度必须等于输入；写满 N 点双边谱（Nyquist 实数化 + 共轭补全）；错误集新增 `BufferSizeMismatch`。测试用哨兵缓冲区覆盖 f32/f64 与奇数长度。
- [x] **P0-2 导出并补全 IFFT**。`ifftInPlace` 改为复用 `fftInPlace`，任意长度可用，并从 `fft.zig` 导出及提供 f32/f64 别名；1000/1009/1024/1200 往返测试通过。
- [x] **P0-3 修 Bluestein 相位**。先算 `k*k mod (2n)`，相位用 f64 计算再转 T；f32 n=65537 纯音泄漏断言 < 1e-5。
- [x] **P0-4 修 CLI**。`takeByte` 顺序消费字节、跳过 argv[0]；单个 Complex(f32) 采样并原地 FFT，内存上限 2^21 比特；`readSamples` 回归测试覆盖“不是 peek”。
- [x] **P0-5 输入校验与错误集**。`fft` 拒绝长度不匹配，空输入为 no-op；`fftR2C`/`ifft`/`mixed`/`parallel` 使用显式错误集；`optimizedDFTInPlace` 改用调用方 allocator。
- [x] **P0-6 清理死分支与重复阈值**。删除 `n % 4 == 0 and isPowerOfTwo(n/4)` 分支；`HUGE_DATA_THRESHOLD` 只保留 `fft_parallel` 的 1_000_000；删除未使用的 `SMALL_FFT_THRESHOLD`。

验收：94/94 通过（Zig 0.16.0 与 0.17.1；Debug 与 ReleaseFast）；`zig fmt --check` 干净。

### P1 — 0.3.0：性能

- [x] **P1-1 Radix-4 去蝶形三角函数**。每个 stage 预计算 W_stage^j 并复用；1024 点 f64 从约 31 µs 降到 12.3 µs，4096/16384 约 56/320 µs。ReleaseFast 下 Radix-4 比 Radix-2 快约 1.5–1.8×。
- [x] **P1-2 删除小尺寸 DFT 捷径**。`fft()` 64/256 点从 29/342 µs 降到 0.5/2.1 µs；1024 点约 10.5 µs（略高于 <10 µs 目标）。
- [x] **P1-3 混合基（2/3/5/7）**。递归 DIT 拆分小因子；1000/1200 in-place 从 163.9/294.9 µs 降到 74.0/91.8 µs，4410 为 411.9 µs；含素因子或大素数的长度回退 Bluestein。
- [x] **P1-4 Plan/scratch API**。`fft.Plan` 缓存 per-stage twiddle 与 split scratch；4^k 和 2·4^k 的 transform 零分配，1024/4096/512/2048 分别快 1.49/1.43/1.65/1.38×；其他长度回退无状态 `fftInPlace`。
- [x] **P1-5 实数输入打包**。N/2 点复数 FFT + O(N) 解缠；`fftR2C` 1024/4096/16384 从 31/189/837 µs 降到 10.5/51/308 µs，`fft()` 不再计算被丢弃的 magnitude。
- [x] **P1-6 去掉虚假 SIMD/并行表述**。README 与模块注释不再声称 SIMD/并行；`fftParallelSIMD`/`fftHugeDataParallel` 改名为 `fftPow2Auto`/`fftLargeAuto`，`fftRadix*SIMD` 改为 `fftRadix*Unrolled`/`fftRadix4InPlace`。
- [x] **P1-8（追加）2·4^k 混合拆分**。512/2048/8192… 拆成两个 N/2 Radix-4 FFT 再合并；512 点 in-place 6.7 µs，`fft()` 1024 点 8.6 µs、16384 点 172 µs。
- [ ] **P1-7（可选，未做）小尺寸 comptime 特化**。64/128/256/512/1024 的常量 twiddle + 展开蝶形。

验收：105/105 通过（Zig 0.16.0 与 0.17.1，Debug 与 ReleaseFast）。P1-8 完成后 `fft()` 1024 点为 8.6 µs；P1-3 支持 2/3/5/7 混合基；P1-4 的 Plan 已覆盖 4^k 与 2·4^k；P1-7 留待后续。

### P2 — 0.3.1：基准、测试、文档

- [x] **P2-1 重写基准**。zbench `addParam` 为每个 (类型, 长度, 模式) 建独立 context；输入预生成、计时区只含 FFT；修正单位；输出 ns/op、MSamples/s、MFLOP/s；`--size` 不再重复注册。
- [x] **P2-2 性能测试与单元测试分离**。删除 `src/fft/performance.zig`；`zig build test` 只做正确性（105 个用例，约 0.9 s）。
- [x] **P2-3 CI**。`zig fmt --check` 阻断；构建 examples；Debug + ReleaseFast 测试；矩阵固定 0.16.0/0.17.1；0.17 跑 bench smoke 并上传输出。移除计时测试后 `failed command ... --listen=-` 噪音消失。
- [x] **P2-4 文档对齐**。安装改为 `zig fetch`；移除 `TEST_REPORT.md` 链接；bench 章节、examples、测试数已更新。
- [x] **P2-5 死代码**。删除 `performance.zig`、`twiddle.zig`、`types.zig` 及 `normalize`/`calcMagnitude`/`checkFftInput`；`TwiddleFactorTable` 导出随之移除。
- [x] **P2-6 基准记录**。已用新 bench 重新生成 `BenchLog.txt`（40 个基准，f32/f64，64–16384 加 1000/1200）。

### P3 — 之后

- [x] 2D FFT（`fft2d`/`ifft2d`）、`fftShift`/`ifftShift`（含 2D）、Hann/Hamming/Blackman 窗、STFT/ISTFT。
- [x] 批量接口 `fftBatch`/`ifftBatch`（复用 `Plan`）。
- [ ] 与 pocketfft/FFTW 的对比基准，给出公开数据（需要外部 baseline）。
- [x] `CHANGELOG.md`、examples 构建、0.3.7 tag；Zig 包索引仍需要发布者账号。
- [x] C ABI 评估：暂不导出。Zig 泛型、allocator 与错误集和稳定 C ABI 不匹配，留到 1.0 之后。

## 性能基线（0.2.0 → 0.3.3）

同一台机器、同一个 `std.heap.smp_allocator` 的独立探针（Zig 0.17.1，ReleaseFast，macOS；单次运行均值）。这不是严谨基准，zbench 重写仍在 P2。单位 µs。

| 项 | 0.2.0 | 0.3.0 | 目标 |
|---|---|---|---|
| `fft()` 64 点 f64 | 29.4 | 0.53 | < 2 ✓ |
| `fft()` 256 点 f64 | 342.5 | 2.12 | < 10 ✓ |
| `fft()` 1024 点 f64 | 31.2 | 10.46 | < 10（接近） |
| `fft()` 4096 点 f64 | 202.7 | 53.65 | — |
| `fftInPlace` 1024 点 f64 | 30.1 | 11.95 | < 15 ✓ |
| `fftInPlace` 4096 点 f64 | 159.2 | 56.90 | — |
| `fftInPlace` 16384 点 f64 | 742.8 | 317.33 | — |
| `fftInPlace` 65536 点 f64 | 3502.6 | 1499.17 | — |
| `fftInPlace` 1000 点 f64 | 1785.6 | 163.89 | — |
| `fftInPlace` 1200 点 f64 | 573.0 | 294.93 | — |
| `fftR2C` 1024 点 f64 | 31.2 | 10.54 | — |
| `fftR2C` 4096 点 f64 | 189.0 | 51.43 | — |
| `fftR2C` 16384 点 f64 | 837.4 | 308.00 | — |
| Radix-4 vs Radix-2（1024） | 31.1 / 20.0（0.64×） | 12.3 / 19.6（1.60×） | R4 更快 ✓ |

0.3.1 追加（zbench，ReleaseFast，f64）：`fft()` 1024/4096/16384 为 8.64/39.9/172.1 µs；
in-place 512/2048/8192 为 6.48/30.7/130.7 µs。

0.3.2 混合基：in-place 1000/1200/4410 为 74.0/91.8/411.9 µs（1000/1200 此前为 163.9/294.9）。
0.3.3 Plan：同一长度重复变换时，512/1024/2048/4096 的 plan/stateless 比值为 1.65/1.49/1.38/1.43×。
完整数据见 [BenchLog.txt](BenchLog.txt)。

## 工具链

- Zig 0.17.1：PATH 中的 `zig`。
- Zig 0.16.0：`~/opt/zig-x86_64-macos/0.16.0/zig`。
- 两者都必须通过 `zig build` 与 `zig build test`；0.16.0 下不构建 bench（zbench 需要 0.17+）。

## 兼容与发布

- 0.x 阶段允许破坏性变更，但 P0 涉及的签名变化要写进 CHANGELOG，并保留一版弃用别名。
- 正向变换不做归一化；IFFT 除以 N（与 NumPy/MATLAB 一致）。这一点要在 API 文档里写清楚。
- `std.Io`/`std.process.Init` 只出现在 CLI、bench 和测试里；库模块保持只依赖 `std` 核心部分。

## 贡献检查

- `zig fmt build.zig src/`
- `zig build`
- `zig build test`
- `zig build test -Doptimize=ReleaseFast`
- `~/opt/zig-x86_64-macos/0.16.0/zig build test`
- 修 bug 必须带回归测试；性能改动必须附重写后的基准数据。
