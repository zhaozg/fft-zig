# ROADMAP

本文件取代原 `MIGRATION.md`：v1.x → v2.x 的迁移信息保留在「已完成的迁移」一节，后续计划按优先级列在后面。

## 定位

fft-zig 是 Zig 的纯依赖 FFT 模块，编译期泛型 `f32`/`f64`，支持 2/4 的幂、任意长度（Bluestein）和原地复数变换。仓库里的 `fft` 可执行文件是一个 GMT0005/NIST STS 频谱检验工具，也是这个库的第一个真实用户。

排序原则：正确性和内存安全优先于性能，性能优先于功能扩张。

## 0.1.3 基线（P0 修复前，2026-12）

- Zig 0.16.0 / 0.17.1；`zig build`、`zig build test`（当时 82 个测试）通过，`zig fmt` 干净。
- 算法：Radix-2、Radix-4、n≤256 的朴素 DFT、非 2/4 幂的 O(n²) DFT（<1024）与 Bluestein（≥1024）。
- 公开 API：`fft`、`fftInPlace`、`fftR2C`、`dft`、`fft_f64`/`fft_f32`、`fftInPlace_f64`/`fftInPlace_f32`、`Complex`（f64 别名）、`TwiddleFactorTable`。

已确认的缺陷（2026-12，Zig 0.17.1，ReleaseFast，macOS）：

| 问题 | 现象 | 0.2.0 状态 |
|---|---|---|
| `fft()` 输出未初始化 | 输入 N 点时只有前 N/2+1 个谱线被写入，其余按 `output.len` 被拷贝；对全谱求功率会得到 inf/NaN | 已修（P0-1） |
| IFFT 受限 | 非 2/4 幂返回 `InvalidSize`，且 `fft.zig` 未导出 | 已修（P0-2） |
| 小尺寸 DFT 悬崖 | `fft()` 64/128/256 点约 36/97/342 µs，512 点反而 26 µs | 待办（P1-2） |
| Radix-4 慢于 Radix-2 | 1024 点 33.5 µs vs 19 µs（ReleaseFast），与 README 声称相反 | 待办（P1-1） |
| f32 Bluestein 精度 | 65537 点纯音峰值误差 0.63，最大泄漏为 N 的 5.1e-4 | 已修（P0-3） |
| 基准失效 | 所有尺寸共用同一全局上下文，实际都按 1024 点计时 | 待办（P2-1） |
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
| `VectorF64` | `@Vector(4, T)`；`src/fft/types.zig` 里有 `Vector4`/`Vector8`/`VectorComplex`，但没有从 `fft.zig` 导出 |
| `VectorF64x8` | `@Vector(8, T)` |
| `VectorComplex` | `VectorComplex(T)` 或自定义结构体（仅内部可用） |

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
- 迁移不会因为泛型本身变慢；实际差异以重构后的基准为准（当前基准不可信，见 P2-1）。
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

- [ ] **P1-1 去掉 Radix-4 蝶形里的三角函数**。预计算 N/2 或 1/4 波表，按索引取值；重写后 1024 点 f64 目标 < 15 µs。
- [ ] **P1-2 删掉 n≤256 的朴素 DFT 捷径**。2 的幂直接走 FFT；`fft()` 目标 64 点 < 2 µs、256 点 < 10 µs。
- [ ] **P1-3 真混合基**。支持 3/5 因子，避免 1000、1200 这类长度落到 O(n²) 或 Bluestein；给出与 Bluestein 的切换点。
- [ ] **P1-4 Plan/scratch API**。缓存 twiddle、bit-reversal、Bluestein 核；一次变换不再做 3–4 次分配。
- [ ] **P1-5 实数输入专用路径**。N 个实数打包成 N/2 复数做一次半长 FFT，再解缠；不再计算随后丢弃的 magnitude。
- [ ] **P1-6 SIMD 与并行要有实测依据**。要么用 SoA/`@Vector(4)` 真正向量化并在基准里体现，要么删掉 README 的 “SIMD/并行” 表述，并把 `fftParallelSIMD` 改名。
- [ ] **P1-7（可选）小尺寸 comptime 特化**。64/128/256/512/1024 的常量 twiddle + 展开蝶形；音频场景收益最大。

### P2 — 0.4.0：基准、测试、文档

- [ ] **P2-1 重写基准**。每个 benchmark 用独立上下文（不要共享全局 `size`）；数据在计时区外生成；对输出用 `doNotOptimizeAway`；warmup + 中位数；报告 ns/op、MSamples/s、Mflop/s；修正 ns→s 的 `/1e9` 和吞吐量单位。
- [ ] **P2-2 性能测试与单元测试分离**。`zig build test` 只做正确性；计时循环移到独立的 step。（重复的两个 test step 已在 P0 合并为一个。）
- [ ] **P2-3 CI**。`zig fmt --check` 改为阻断；构建 examples；加 ReleaseFast 测试；Zig 版本矩阵固定到已发布版本；基准可做 smoke；排查 `zig build test` 成功时仍打印 `failed command ... --listen=-` 的噪音。
- [ ] **P2-4 文档对齐**。删除或修正 README 中未经验证的表述（“46/46”、“5M”、“Radix-4 快 60-64%”、“SIMD/并行”、“GSL-level”）；修正安装 URL/哈希和缺失的 `TEST_REPORT.md`；迁移链接已指向本文件。
- [ ] **P2-5 死代码**。`twiddle.zig` 的表、`types.zig` 的 Vector、`normalize`/`calcMagnitude`/`checkFftInput`、`computeHugeR2C` 要么接入，要么删除。
- [ ] **P2-6 基准记录**。用重写后的 bench 重新生成 `BenchLog.txt`，并在 README 标注机器与优化模式。

### P3 — 之后

- [ ] 批量/2D/STFT 与窗函数、`fftShift`。
- [ ] 与 pocketfft/FFTW 的对比基准，给出公开数据。
- [ ] 发布到 Zig 包索引，补 CHANGELOG 与示例构建步骤。
- [ ] 评估 C ABI 导出（只读接口，不承诺跨版本稳定）。

## 性能基线（0.1.3）

当前数据来自本机单独探针（Zig 0.17.1，ReleaseFast，macOS），只用于判断趋势；重写基准后替换。

| 项 | 当前 | 0.3.0 目标 |
|---|---|---|
| `fft()` 64 点 f64 | 36 µs | < 2 µs |
| `fft()` 256 点 f64 | 342 µs | < 10 µs |
| `fft()` 1024 点 f64 | 58 µs | < 10 µs |
| Radix-4 1024 点 f64 | 33.5 µs | < 15 µs |
| f32 Bluestein 65537 点泄漏/N | 5.1e-4（0.1.3） | < 1e-5（0.2.0 已达成） |
| IFFT n=1000 | `error.InvalidSize`（0.1.3） | 正常往返（0.2.0 已达成） |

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
