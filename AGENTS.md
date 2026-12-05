# AGENTS.md

面向在本仓库里改代码、跑测试、发版本的 AI/自动化代理。人类用户请看
[README.md](README.md)；版本历史看 [CHANGELOG.md](CHANGELOG.md)；后续计划看
[ROADMAP.md](ROADMAP.md)。

## 项目是什么

fft-zig 是一个纯 Zig 的 FFT 库，当前版本 **0.7.1**。编译期泛型 `f32`/`f64`，
不依赖 C 库；仓库里的 `fft` 可执行文件是 GMT0005/NIST STS 频谱检验 CLI。

公开能力：

- 1D：`fft`（实数）、`fftInPlace`（复数）、`fftR2C`、`ifftInPlace`、`dft`。
- 任意长度：2/3/5/7 混合基；无小因子回退 Bluestein。
- `Plan`：4^k、2·4^k、Bluestein、混合基的重复变换。
- 2D：`fft2d` / `ifft2d`（复数）、`rfft2d` / `irfft2d`（实数紧凑谱）。
- 批量：`fftBatch` / `ifftBatch`、`fftBatchReal` / `ifftBatchReal`；pow4 批量有 4-lane SIMD 路径。
- 实数流：`RealPlan`（400/512 每帧零分配，magnitude/power；512 不依赖 vDSP；支持 4 帧批量 SIMD）。
- 信号：`stft` / `istft`（可选 centering）、`fftShift`、Blackman-Harris/Kaiser 窗。
- 基准：zbench；FFTW 对比见 [PERFORMANCE.md](PERFORMANCE.md)。

## 工具链

- 默认：PATH 中的 `zig`（当前 0.17.1）。
- 兼容：`~/opt/zig-x86_64-macos/0.16.0/zig`。
- 两个版本都必须通过 build/test；`bench` 只在 0.17+ 可用（zbench 0.14.1）。
- zBench 只是基准工具，声明为 lazy dependency；下游普通依赖不应下载它。
- 包对外入口是 `b.addModule("fft", ...)`；下游用 `dependency.module("fft")`。
- CI 矩阵：Ubuntu/macOS/Windows × 0.16.0/0.17.1；bench smoke 只在 Ubuntu/0.17。

## 必跑检查

```bash
zig fmt --check build.zig src/ examples/
zig build
zig build examples
zig build test
zig build test -Doptimize=ReleaseFast
~/opt/zig-x86_64-macos/0.16.0/zig build test
```

改性能时额外：

```bash
zig build bench -Doptimize=ReleaseFast -Dbench-size=1024 -Dbench-type=f64
```

改 CLI 或跨平台代码时，至少做一次目标平台交叉编译：

```bash
zig build -Dtarget=x86_64-windows-gnu
zig build -Dtarget=aarch64-macos
```

## 源码地图

| 路径 | 职责 |
|---|---|
| `src/fft.zig` | 公开导出、`fft` 输出契约、`dft` |
| `src/fft/fft_r2c.zig` | 实数 N/2 复数打包 + 解缠 |
| `src/fft/fft_inplace.zig` | 长度分派：Radix-2/4、split、混合基 |
| `src/fft/fft_radix4.zig` | Radix-4 内核与 Radix4Plan |
| `src/fft/fft_radix2split.zig` | 2·4^k 拆成两个 N/2 Radix-4 |
| `src/fft/fft_mixed.zig` | 2/3/5/7 递归混合基 |
| `src/fft/bluestein.zig` | Bluestein 与可复用 Plan |
| `src/fft/plan.zig` | 对外 `Plan` 分派与 scratch |
| `src/fft/real_plan.zig` | 可复用实数 FFT Plan（幅度/功率谱） |
| `src/fft/dsp.zig` | 2D、STFT、窗、shift、batch |
| `src/fft/batch_simd.zig` | 批量 pow4 的 4-lane SIMD 内核 |
| `src/main.zig` | GMT0005 CLI |
| `src/test.zig` | 测试入口，显式导入各测试模块 |

## 硬性约定

- 正向变换不归一化；IFFT 除以 N。新 API 必须写清归一化。
- `fft()` 要求 `input.len == output.len`，写满双边谱；不支持自动补零。
- `fftR2C` 的 `output` 是交织 re/im，至少 `2*(n/2+1)` 个 T；`magnitude` 至少
  `n/2+1`。
- `Plan`/`RealPlan` 持有 scratch，不可重入、非线程安全；`transform` 的 data 长度
  必须等于 init 时的 n。多线程必须每线程独立初始化。
- 库代码不依赖 `std.Io`/`std.process.Init`；这些只出现在 CLI、bench、测试。
- 分配器必须由调用方传入；内部不要偷偷用 `page_allocator`（CLI/bench 除外）。
- 错误集显式；不要用 `anyerror` 掩盖新错误。
- 新的公开 API 必须同时覆盖 f32/f64 测试，但 API 本身只写泛型；不要新增 per-type 别名。
- `fft_f64` / `fft_f32` / `fftInPlace_*` / `ifftInPlace_*` 是 0.x 兼容别名，不是新 API 的模板。

## 性能规则

- 没有 BenchLog 前后数据，不得声称“更快”；SIMD/线程池同理。
- 基准必须：同机、同优化模式（ReleaseFast）、同 allocator、数据在计时区外、
  结果用 `doNotOptimizeAway`。zbench 的每个 case 用独立 context（`addParam`）。
- 当前基线（单线程，i7-1068NG7，FFTW 3.3.11）：对比见 `PERFORMANCE.md`；
  2 的幂复数慢 1.7–3.2×、实数慢 2.2–6.8×，非 2 幂慢 3.0–4.6×。
- 改内核前先想清楚是算法、twiddle、内存布局还是编译器问题；不要给 AoS 循环
  硬加 SIMD 后直接宣称提升。单次 FFT 的 SoA 原型已证明数据搬运会吃掉收益；
  当前 SIMD 只用于批量 pow4 的 4-lane 路径。
- 小尺寸优先让用户用 `Plan`：64/128/256 的 Plan 为 0.32/0.73/1.55 µs，已接近
  FFTW；comptime 固定内核的收益主要是省一次性 twiddle 构建，暂不实现。
- 大 N 线程池已验证收益不足（最好 1.17×），不要重复接入；除非新硬件/新
  six-step 实现给出 ≥1.3× 且有跨平台线程测试。

## 测试规则

- 每个 bug 修复带回归测试；每个新长度类补 DFT 对比。
- 属性测试在 `src/fft/property_tests.zig`；新增长度请加进去。
- 分配失败用 `std.testing.checkAllAllocationFailures`。
- 不要往 `zig build test` 里塞计时循环；计时只在 `zig build bench`。
- 测试必须确定性；随机种子固定。

## CI 与跨平台

- `.gitattributes` 强制 LF；Windows 上 CRLF 会让 `zig fmt --check` 全红。
- 格式检查只在 Ubuntu 跑，其余平台跑 build/examples/tests。
- Windows CLI 参数必须用 `Args.Iterator.initAllocator`，不能 `Args.iterate`。
- 新增平台相关代码时，先本地交叉编译；CI 首跑可能还要修。

## 发布流程

1. 改 `build.zig.zon` 和 `src/bench.zig` 的版本号。
2. 写 `CHANGELOG.md`；更新 `ROADMAP.md`、`README.md`、`BenchLog.txt`。
3. 跑必跑检查 + 性能对比。
4. commit，`git tag X.Y.Z`，push main 和 tag。
5. 更新 README 的 `zig fetch` tag URL。

## 已知陷阱

- `fft_mixed` 对大素数余项会回退 Bluestein；不要假设所有混合基路径都零分配。
- Bluestein 的 2 的幂子 FFT 必须走 Radix-4/split；用纯 Radix-2 会掉 f32 精度。
- `checkAllAllocationFailures` 只验证失败路径不泄漏，不证明算法正确。
- Windows 的 `std.Io`/路径/换行比 Linux 更容易出问题；优先用跨平台测试。
- `TwiddleFactorTable` 在 0.3.4 已移除；旧文档不要照抄。

## 不要做

- 不要恢复 n≤256 的朴素 DFT 捷径（除非基准证明更好）。
- 不要在 Radix-4 蝶形里逐次调用三角函数。
- 不要在 README 写未验证的“GSL-level”“5M”“SIMD/并行”。
- 不要为 64–1024 引入 comptime 固定内核；除非新的基准显示 Plan 不够。
- 不要为 2D/STFT/批量/Plan 新增 f32/f64 别名；需要固定精度的集成方自己定义。
- 不要在没有 CHANGELOG 说明的情况下改公开 API。
