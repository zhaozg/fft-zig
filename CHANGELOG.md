# Changelog

本文件记录 fft-zig 的发布版本。0.x 阶段允许破坏性变更。

## 0.7.1

- 新增 `RealPlan.powerSpectrumBatch`：4 帧 4-lane；512 点约 1.76×，400 点
  回退单帧。首次调用惰性建立批量缓冲，之后每批零分配。
- 512 单帧 SIMD/radix-8 评估后不合并；批量 4-lane 作为当前路径。
- 130 → 132 个测试；`zig build test` 两版本通过。

## 0.7.0

- 新增 `RealPlan(T)`：复用 N/2 打包 Plan、帧缓冲和谱缓冲，`powerSpectrum`
  支持 magnitude/power，输入可短于 n 时补零；400/512 点每帧零分配。
- 512 点路径为纯 Zig 实现，不依赖 vDSP；预计算解缠 twiddle 并融合幅度/功率，
  512 点约 2.87 µs/帧，400 点约 5.01 µs/帧。
- 明确 `Plan`/`RealPlan` 线程语义：不可重入，每个线程独立实例；库不内置线程池。
- 130 个测试；Zig 0.16.0 / 0.17.1。

## 0.6.2

- 包对外入口改为 `b.addModule("fft", ...)`；下游可直接
  `b.dependency("fft", ...).module("fft")`，修复 README 示例无法使用的问题。
- `zBench` 改为 lazy dependency；普通下游构建不会下载它，只有
  `zig build bench` 才抓取。
- 无库实现/性能变化；测试仍为 128 个用例。

## 0.6.1

- `fftBatch` 增加 4-lane SIMD 路径：pow4、≥4 块、64–1024 点，相对 Plan
  批量路径快 1.4–1.9×；其他情况回退 Plan。
- 单次 FFT 的 SoA 原型保持不启用。
- 测试增至 128 个用例。

## 0.6.0

- 混合基组合改用 comptime 因子根，并为 `m==1` 增加底层 codelet；
  1000/1200/4410 点从 65.8/82.2/424.0 µs 降到 24.7/35.0/144.9 µs。
- 评估 SoA + `@Vector(4)` Radix-4：原型比 AoS 慢 0.55–0.88×，不合并。
- 测试保持 124 个用例。

## 0.5.0

- 新增实数二维 FFT `rfft2d` / `irfft2d`，输出紧凑的 `rows×(cols/2+1)` 谱。
- 新增批量实数 FFT `fftBatchReal` / `ifftBatchReal`，每块 `n/2+1` 个 bin。
- STFT/ISTFT 新增 `center` 选项（`stftWithOptions` / `istftWithOptions`）。
- 窗函数新增 Blackman-Harris 与 Kaiser（`kaiserWindow`）。
- 测试增至 124 个用例。

## 0.4.0

- 建立 FFTW 3.3.10 单线程对比基线（见 PERFORMANCE.md）：2 的幂慢 1.6–2.7×，非 2 幂慢约 9–10×。
- `Plan` 扩展到 Bluestein 和混合基长度：素数/无小因子长度重复变换快 1.8–2.3×；混合基缓存 scratch。
- 评估 SIMD 与线程池：暂不合并，优先留给混合基 codelet 与 SoA Radix-4。
- 属性测试累计 115 个用例。

## 0.3.8

- CI matrix 扩到 Ubuntu/macOS/Windows，Debug + ReleaseFast。
- 新增随机长度属性测试与 allocator 失败注入测试（共 113 个用例）。
- 补全 `fft`/`fftR2C`/`fftInPlace`/`Plan`/`window` 等公开 API 的文档契约。

## 0.3.7

- 新增 `fftBatch` / `ifftBatch`，一次处理多个等长复数 FFT；内部复用 `Plan`。

## 0.3.6

- 新增 `stft` / `istft`：完整窗口 STFT，WOLA 重叠相加与窗平方归一化。
- 新增 f32/f64 STFT 往返测试。

## 0.3.5

- 新增 `fft2d` / `ifft2d`，行优先复数数据，行列复用 `Plan`。
- 新增 `fftShift` / `ifftShift` 及 2D 版本。
- 新增 rectangular / Hann / Hamming / Blackman 窗。
- 新增 2D DFT 对比、奇数尺寸与搬移测试。

## 0.3.4

- 安装文档改为 `zig fetch --save`，移除占位 URL/hash 和缺失的 TEST_REPORT 链接。
- 删除未使用的 `twiddle.zig`、`types.zig`、`normalize`、`calcMagnitude`、`checkFftInput`。
- **Breaking**: 不再导出 `fft.TwiddleFactorTable`。

## 0.3.3

- 新增可复用 `fft.Plan`：缓存 per-stage twiddle 与 split scratch。
- 4^k / 2·4^k 长度的 `Plan.transform` 零分配；其他长度回退无状态路径。
- 重复变换比无状态快 1.4–1.65×（512–4096）。

## 0.3.2

- 新增 2/3/5/7 递归混合基 FFT；无小因子时回退 Bluestein。
- 1000/1200 点 in-place 从 163.9/294.9 µs 降到 74.0/91.8 µs。

## 0.3.1

- 重写 zbench 基准：独立 context、计时区外准备数据、修正单位、输出 ns/op 与 MFLOP/s。
- 单元测试移除计时循环；CI 增加格式阻断、examples、ReleaseFast、0.17 bench smoke。
- 新增 2·4^k 拆分 FFT（两个 N/2 Radix-4 + 合并）。
- examples 适配 0.17 并接入构建。

## 0.3.0

- Radix-4 按 stage 预计算 twiddle；1024 点 f64 从约 31 µs 降到 12.3 µs。
- 删除 n≤256 朴素 DFT 捷径；实数输入改为 N/2 复数打包 + O(N) 解缠。
- 移除虚假 SIMD/并行表述，内部符号改名。

## 0.2.0

- **Breaking**: `fft()` 要求输入/输出等长，写满双边谱；新增 `BufferSizeMismatch`。
- 导出任意长度 `ifftInPlace`。
- 修复 Bluestein f32 相位精度、CLI 读取/cli 内存上限、错误集与 allocator 使用。
- 2/3/5/7 之外的任意长度仍走 Bluestein。

## 0.1.x

- 初始 f64 FFT：Radix-2/4、Bluestein、实数 FFT、GMT0005 CLI、测试与基准。
