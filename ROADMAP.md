# ROADMAP

fft-zig 0.7.0 已发布。当前状态、限制和后续任务如下；版本细节见
[CHANGELOG.md](CHANGELOG.md)，基准见 [BenchLog.txt](BenchLog.txt)，FFTW 对比见
[PERFORMANCE.md](PERFORMANCE.md)。

## 当前状态

- 版本 `0.7.0`，tag 已推送；Zig 0.16.0 / 0.17.1，130 个正确性测试。
- 1D：实数 `fft`、复数 `fftInPlace`、`fftR2C`、`ifftInPlace`、参考 `dft`。
- 任意长度：2/3/5/7 混合基；没有小因子时回退 Bluestein。
- `Plan`：4^k、2·4^k、Bluestein、混合基；前两者与 Bluestein 的 transform 零分配。
- `RealPlan`：400/512 等实数音频帧的复用 Plan，`powerSpectrum` 支持 magnitude/power，512 不依赖 vDSP。
- 2D：`fft2d`/`ifft2d`（复数）、`rfft2d`/`irfft2d`（实数紧凑谱）。
- 批量：`fftBatch`/`ifftBatch`、`fftBatchReal`/`ifftBatchReal`；pow4 批量有 4-lane SIMD。
- 信号：`stft`/`istft`（可选 centering）、`fftShift`、Blackman-Harris/Kaiser 窗。
- CLI：GMT0005/NIST STS 检验；输入上限 2^21 比特。

关键性能（单机、ReleaseFast、f32 实数幅度谱）：

| 项 | 量级 |
|---|---:|
| `RealPlan` 400 | ~5.01 µs/帧 |
| `RealPlan` 512 | ~2.87 µs/帧 |
| zllama vDSP 512（参考） | ~0.585 µs/帧 |
| zllama DFT 400（参考） | ~154 µs/帧 |

## 线程模型

- 无内置线程池；单次大 N 不自动并行。
- `fft`/`fftInPlace`/`fftR2C`/2D/STFT 等无状态调用可并发，前提是 allocator
  线程安全且输入/输出不共享。
- `Plan`/`RealPlan` 持有 scratch，**不可重入、不能跨线程共享**；每个线程或
  音频流独立 `init`。
- 共享 allocator 推荐 `std.heap.smp_allocator`；`std.testing.allocator` 不适合
  并发测试。

## 已知限制

- 混合基递归中的大素数余项仍回退 Bluestein，可能分配。
- 单次 FFT 没有可用 SIMD；批量 pow4 的 4-lane 是唯一 SIMD 路径。SoA 单次 FFT
  原型因数据搬运开销更大而未采用。
- `RealPlan` 512 比 vDSP 慢约 4.9×；30 秒音频约多 7 ms，接受为无框架依赖的代价。
- `fft()` 要求输入输出等长，不支持自动补零；补零由调用方构造输入。
- 2D 实数版输出 `rows×(cols/2+1)` 紧凑谱。
- STFT 默认只处理完整窗口；`center` 选项补零并在 ISTFT 裁剪，边界仍依赖窗覆盖。
- 没有 C ABI；`TwiddleFactorTable` 在 0.3.4 移除。
- 基准数据来自单台 macOS 机器，不能直接外推到其他 CPU/编译器。
- Zig 0.16/0.17 的 `std.Io`/`std.process.Init` 仍在变化，升级需同时跑两版本测试。

## 已完成（摘要）

| 版本 | 主题 |
|---|---|
| 0.5.0 | 实数 2D、批量实数、centered STFT、Blackman-Harris/Kaiser |
| 0.6.0 | 混合基 comptime 因子根 / `m==1` codelet；SoA 评估后不采用 |
| 0.6.1 | 批量 pow4 4-lane SIMD（1.4–1.9×） |
| 0.6.2 | 包导出 `module("fft")`、zBench lazy dependency |
| 0.7.0 | `RealPlan`、512 纯 Zig 实数 FFT、无 vDSP、线程语义文档 |

已评估但不接入：

- **大 N 线程池**：4-worker pool 在 262144/1048576 点仅 1.17/1.12×，低于阈值；
  spawn/stage 更差。
- **单次 FFT 的 SoA/`@Vector`**：64–4096 点比 AoS 慢 0.55–0.88×。
- **小尺寸 comptime 固定内核**：Plan 下 64/128/256 已接近 FFTW，固定表收益小。

## 512 点性能分析

`RealPlan(512)` 约 2.87 µs，分解大致为：

- 256 点复数 Plan（Radix-4）约 1.6–2.0 µs；
- 解缠 + magnitude/power 约 0.8 µs；
- 打包约 0.02 µs。

可做的优化：

1. **批量 4 帧**：复用现有 `fftBatch` 的 4-lane SIMD，预计 1.4–1.9×；
   需要 `RealPlan.powerSpectrumBatch` 和 zllama 侧按 4 帧批处理。
2. **单帧 SIMD**：需要专门的真实 FFT/radix-8 或 AVX 内核；SoA 原型已证明
   全量 deinterleave 不划算，固定 256 表只快约 2%，收益不确定。
3. **Radix-8 / split-radix 256**：可能 10–20%，但代码和维护成本高。

当前决定：不为一帧 2.87 µs 引入复杂 SIMD；先完成 zllama 端到端验证。

## 后续任务

### 0.7.x 维护（P0）

- [ ] zllama 应用侧接入：400/512 统一走 `RealPlan`，移除 Accelerate 依赖。
- [ ] log-mel 端到端对比（幅度/功率、最终特征），明确容差；不承诺 bit-exact。
- [ ] `fbank_kaldi` 的逐序 512 点 FFT 保持现状，避免破坏 FunASR 对齐。
- [ ] zllama 多音频流：每流独立 `RealPlan`，共享线程安全 allocator。

### 0.8.0 候选（P1）

- [ ] `RealPlan.powerSpectrumBatch`：4 帧 4-lane，验证 1.4–1.9×。
- [ ] 512 单帧 SIMD / radix-8 可行性；只有稳定收益才合并。
- [ ] Zig 包索引发布（需要发布账号）。
- [ ] 继续观察 FFTW 3.3.11 的差距；不把 vDSP 重新引入。

### 1.0（P2）

- [ ] API 冻结与 semver；复核 `fft_f64` 等兼容别名。
- [ ] 跨平台矩阵（Linux/macOS/Windows，x86_64/aarch64）。
- [ ] C ABI 决策；文档站/教程。

## 暂缓 / 不做

- GPU、f16、C ABI（0.x）、DCT/卷积/相关进核心。
- 未经验证的 SIMD/并行宣传。
- 单次大 N 线程池（收益不足）。

## 工具链

- Zig 0.17.1：PATH 中的 `zig`。
- Zig 0.16.0：`~/opt/zig-x86_64-macos/0.16.0/zig`。
- 两者都必须通过 `zig build` 与 `zig build test`；0.16.0 不构建 bench。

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
