# ROADMAP

fft-zig 0.6.2 已发布。本文只保留当前状态、已知限制和后续任务；版本细节见
[CHANGELOG.md](CHANGELOG.md)，性能原始数据见 [BenchLog.txt](BenchLog.txt)。

## 当前状态

- 版本 `0.6.2`，tag 已推送；Zig 0.16.0 / 0.17.1，130 个正确性测试。
- 1D：实数 `fft`、复数 `fftInPlace`、`fftR2C`、`ifftInPlace`、参考 `dft`。
- 任意长度：2/3/5/7 混合基；没有小因子时回退 Bluestein。
- `Plan`：覆盖 4^k、2·4^k、Bluestein 和混合基；前两者的 transform 零分配。
- 2D：`fft2d` / `ifft2d`（复数、行优先）。
- 批量：`fftBatch` / `ifftBatch`（等长连续块）。
- 信号：`stft` / `istft`（WOLA）、`fftShift` / `ifftShift`（含 2D）、Hann/Hamming/Blackman 窗。
- CLI：GMT0005/NIST STS 离散傅里叶检验，输入上限 2^21 比特。
- 基准：zbench，独立 context，输出 ns/op、MSamples/s、MFLOP/s；CI 在 0.17 上跑 smoke。

ReleaseFast f64 参考值（单机 zbench，完整表见 BenchLog）：

| 项 | 量级 |
|---|---:|
| `fft()` 1024 | ~8.6 µs |
| `fft()` 4096 | ~40 µs |
| `fft()` 16384 | ~172 µs |
| `fftInPlace` 1024 | ~12.5 µs |
| `fftInPlace` 16384 | ~270 µs |
| `fftInPlace` 1000 / 1200 | ~24.7 / ~35.0 µs |
| `Plan` 重复变换（512–4096） | 比无状态快 1.4–1.65× |

## 已知限制

- `Plan` 已覆盖 4^k、2·4^k、Bluestein 和混合基；混合基只缓存 scratch，递归中的大素数回退仍可能分配。
- SIMD 仅覆盖批量 pow4（4-lane）；单次 FFT 的 SoA 原型因数据搬运开销更大而未采用；没有线程池。
- `fft()` 要求输入输出等长，不支持自动补零；补零由调用方构造输入。
- 2D 提供复数 `fft2d` 与实数 `rfft2d`/`irfft2d`；实数版输出 `rows×(cols/2+1)` 紧凑谱。
- STFT 默认只处理完整窗口；`center` 选项会补零并在 ISTFT 裁掉。ISTFT 边界仍依赖窗覆盖。
- 没有 C ABI；`TwiddleFactorTable` 在 0.3.4 移除。
- 基准数据来自单台 macOS 机器，不能直接外推到其他 CPU/编译器。
- Zig 0.16/0.17 的 `std.Io` / `std.process.Init` 仍在变化，升级时需同时跑两版本测试。

## 已完成（摘要）

| 版本 | 主题 |
|---|---|
| 0.2.0 | 正确性与 API 安全：`fft()` 输出契约、任意长度 IFFT、Bluestein f32 相位、CLI 读取 |
| 0.3.0 | 性能：Radix-4 twiddle、实数打包 FFT、删除小尺寸 DFT 捷径 |
| 0.3.1 | 重写 zbench、CI 门禁、2·4^k 拆分 FFT |
| 0.3.2 | 2/3/5/7 混合基 |
| 0.3.3 | 可复用 `Plan` |
| 0.3.4 | 死代码清理、安装文档、移除 `TwiddleFactorTable` |
| 0.3.5 | 2D FFT、`fftShift`、窗函数 |
| 0.3.6 | STFT/ISTFT |
| 0.3.7 | 批量 FFT、CHANGELOG、0.3.7 tag |
| 0.3.8 | 跨平台 CI、属性/分配失败测试、API 文档 |
| 0.4.0 | FFTW 基线、Bluestein/混合基 Plan、SIMD/线程评估 |
| 0.5.0 | 实数 2D、批量实数、centered STFT、Blackman-Harris/Kaiser |
| 0.6.0 | 混合基 comptime 因子根 / `m==1` codelet；SoA 评估后不采用 |
| 0.6.1 | 批量 pow4 4-lane SIMD（1.4–1.9×） |
| 0.6.2 | 包导出 `module("fft")`、zBench lazy dependency |

## 后续任务

### 0.3.x 维护（优先级 P0）

- [x] **跨平台 CI**：Ubuntu/macOS/Windows × 0.16.0/0.17.1；bench smoke 只在 Ubuntu/0.17。
- [x] **属性测试**：随机长度覆盖 2^k、4^k、2·4^k、2/3/5/7 混合、素数；加 allocator 失败注入。
- [x] **API 文档收敛**：`fft`、`fftR2C`、`fftInPlace`、`Plan`、`window` 的缓冲区长度、归一化、线程安全已写入 doc comment。
- [x] **发布检查**：0.5.0 更新 CHANGELOG、BenchLog、tag；安装 URL 指向最新 tag。
- [x] **CI 稳定性**：zbench 固定 0.14.1；BenchLog 记录 CPU/优化模式；bench 只做 smoke。

验收：三平台两版本 Debug/ReleaseFast 全绿（2026-12 首跑已确认）；examples 构建；fmt 干净。

### 0.4.0 性能与规模化（优先级 P1）

先补外部 baseline，再决定优化方向；没有基准数据不写“更快”。

- [x] **外部对比**：当时用 FFTW 3.3.10 单线程（2 的幂慢 1.6–2.7×，非 2 幂慢 9–10×）；最新 3.3.11 数据见 [PERFORMANCE.md](PERFORMANCE.md)。
- [x] **Plan 覆盖任意长度**：Bluestein 缓存 chirp/`FFT(b)`（素数长度 1.8–2.3×）；混合基缓存输出 scratch（收益接近 1×）。
- [x] **SIMD 可行性（评估完成，不采用）**：SoA/`@Vector(4)` 原型在 64–4096 点比 AoS 慢 0.55–0.88×；数据搬运成本高于向量蝶形收益。
- [x] **大 N 并行**：0.6.x 评估完成（4-worker pool 最好 1.17×），未接入。
- [x] **小尺寸 comptime 特化（评估完成：不实现）**。Plan 下 64/128/256 为 0.320/0.731/1.548 µs，已接近或超过 FFTW；一次性 `fftInPlace` 的差距主要来自每次建 twiddle，而 Plan 已消除。固定表只能省这部分，收益小、代码体积和维护成本高。

验收：BenchLog 给出前后数据；无性能回退；105+ 测试全绿。

### 0.5.0 功能与 API（优先级 P2）

- [x] **实数 2D / 批量实数**：`rfft2d`/`irfft2d`、`fftBatchReal`/`ifftBatchReal`。
- [x] **STFT 增强**：`center` 补零与 ISTFT 裁剪；单边/双边仍由调用方选择布局。
- [x] **更多窗**：Blackman-Harris 与 Kaiser（`kaiserWindow`）。
- [x] **API 评审（0.5.0 范围）**：新 API 统一错误集/缓冲区契约；泛型为规范，保留 6 个 0.x f32/f64 兼容别名，新 API 不再加 per-type 别名；1.0 复核。
- [ ] **发布到 Zig 包索引**：需要发布者账号；代码侧准备好 tag、CHANGELOG、示例。

验收：新 API 有 f32/f64 测试和文档；不破坏 0.3.x 公开 API，除非进入下一主版本。

### 0.6.x 性能内核（优先级 P2）

- [x] 混合基 codelet：comptime 因子根 + `m==1` 路径；1000/1200 从 9–10× 缩小到约 3.0–4.6×（FFTW 3.3.11）。
- [x] SoA + `@Vector` Radix-4：原型比 AoS 慢 0.55–0.88×，不替换。
- [x] 批量 pow4 4-lane SIMD：4 个独立变换并行，1.4–1.9×；64–1024 点、≥4 块启用。
- [x] 大 N 线程池（评估完成：不接入）：4-worker pool 在 262144/1048576 点仅 1.17/1.12×，spawn/stage 更差；低于 1.3× 阈值。
- [x] 包导出与依赖：`b.addModule("fft", ...)`；zBench 改为 lazy，下游普通构建不下载。
- [ ] 包索引与发布：补发布账号/密钥后提交。


### 0.7.0 面向 zllama 的实数 FFT（优先级 P2）

依据：zllama 的音频 Mel 前端在 `src/mtmd/fft.zig` 自己封装 Accelerate vDSP；
`n_fft=512` 走 vDSP，`n_fft=400` 回退纯 Zig DFT；`fbank_kaldi.zig` 另有
逐运算序的 512 点 FFT。实测（f32，ReleaseFast，单帧幅度谱）：

| n | zllama | fft-zig `fftR2C` | 结论 |
|---:|---:|---:|---|
| 512 | 0.585 µs | 3.816 µs | vDSP 快 6.5× |
| 400 | 154.0 µs | 4.974 µs | fft-zig 快 31× |

正确性：相对峰值误差约 1e-7（512）、3e-8（400），但非 bit-exact。

- [x] **`RealPlan(T)`**：缓存 N/2 打包复数 Plan、帧缓冲与谱缓冲；`powerSpectrum(frame, out, mode)` 支持 magnitude/power、输入 ≤ n 时零填充；400/512 每帧零分配，其他长度仍可能走 Plan 回退。
- [x] **频谱模式**：`SpectrumMode`（magnitude/power）避免无用的 sqrt；标准 DFT 缩放与 zllama 对齐。
- [ ] **接入顺序**：先替换 qwen3a 的 400 点 DFT 后备；512 点继续用 vDSP，除非完成单帧实数 SIMD。
- [ ] **一致性测试**：对 400/512 帧与 zllama vDSP/DFT 比幅度、功率和最终 log-mel；明确容差，不承诺 bit-exact。
- [ ] **禁止替换**：`fbank_kaldi` 的逐序 512 点 FFT 保持现状，避免破坏 FunASR 对齐。
- [x] **性能目标**：RealPlan 400 点 5.01 µs、512 点 2.81 µs（目标 <6/<3.5）；512 仍慢于 vDSP 0.585 µs。
- [x] **线程语义**：Plan/RealPlan 不可重入；zllama 并行帧处理必须 per-thread plan；README 已给出模式。
- [ ] **0.7.0 发布**：待 zllama 400 点接入与 log-mel 容差验证后再打 tag。

验收：400 点 Mel 端到端误差可接受；512 点不回归 vDSP 路径；新增 f32/f64 与零分配测试。

### 1.0（优先级 P3）

- [ ] API 冻结与 semver 承诺；复核 `fft_f64` 等兼容别名是否继续保留（默认保留）。
- [ ] 跨平台矩阵（Linux/macOS/Windows，x86_64/aarch64）。
- [ ] C ABI 决策：若做，只导出稳定 C 子集；否则明确不支持。
- [ ] 文档站/教程：1D、2D、STFT、Plan、基准复现。

## 暂缓 / 不做

- **GPU / f16**：当前需求不足，维护成本高。
- **C ABI**：与 Zig 泛型、allocator、错误集冲突；1.0 前不做。
- **DCT / 卷积 / 相关**：可在上层组合现有 FFT；没有明确需求前不进核心。
- **未经验证的 SIMD/并行宣传**：没有基准和实现就不写。

## 工作方式

1. 正确性优先：每个 bug 修复带回归测试；每个新长度类补 DFT 对比。
2. 性能改动必须附 BenchLog 前后数据（同机、同优化模式、同 allocator）。
3. 任何公开 API 变化写进 CHANGELOG；0.x 允许破坏，但要说明迁移方式。
4. 文档只写已验证的事实；README 不保留“GSL-level”“5M”“SIMD”这类无证据表述。

## 工具链

- Zig 0.17.1：PATH 中的 `zig`。
- Zig 0.16.0：`~/opt/zig-x86_64-macos/0.16.0/zig`。
- 两者都必须通过 `zig build` 与 `zig build test`；0.16.0 不构建 bench（zbench 需要 0.17+）。

## 贡献检查

```bash
zig fmt --check build.zig src/ examples/
zig build
zig build examples
zig build test
zig build test -Doptimize=ReleaseFast
~/opt/zig-x86_64-macos/0.16.0/zig build test
zig build bench -Doptimize=ReleaseFast -Dbench-size=1024 -Dbench-type=f64
```

- 性能改动附 `BenchLog.txt` 更新。
- 新 API 同时覆盖 f32/f64，并补错误路径。
