# fft-zig

Zig FFT（快速傅里叶变换）实现，编译期泛型 `f32`/`f64`，支持实数输入、原地复数变换和任意长度。

## 特性

- **泛型浮点类型**：支持 `f32` 和 `f64`，通过 `comptime T: type` 参数指定
- **Twiddle 表**：Radix-4 按级预计算，避免每个蝶形调用三角函数
- **多种算法**：Radix-2、Radix-4、实数打包 FFT、Bluestein 任意长度
- **向后兼容**：提供 `fft_f64` 等别名，旧代码无需修改

## 快速开始

### 安装

```bash
zig fetch --save https://github.com/zhaozg/fft-zig/archive/refs/tags/0.7.1.tar.gz
```

`zig fetch` 会把 `fft` 依赖的 URL 和 hash 写进 `build.zig.zon`。生产环境建议把
URL 换成固定 tag/commit。`zBench` 是基准工具，声明为 lazy dependency；
普通 `b.dependency("fft", ...).module("fft")` 不会下载它，只有执行
`zig build bench` 才会抓取。然后在 `build.zig` 中添加：

```zig
const fft_module = b.dependency("fft", .{ .target = target, .optimize = optimize }).module("fft");
exe_mod.addImport("fft", fft_module);
```

### 基本用法

```zig
const std = @import("std");
const fft = @import("fft");

pub fn main() !void {
    var gpa = std.heap.GeneralPurposeAllocator(.{}){};
    defer _ = gpa.deinit();
    const allocator = gpa.allocator();

    const N = 1024;

    // 使用 f32（更快，内存更少）
    const input_f32 = try allocator.alloc(f32, N);
    defer allocator.free(input_f32);
    // ... 填充数据 ...
    const output_f32 = try allocator.alloc(std.math.Complex(f32), N);
    defer allocator.free(output_f32);
    try fft.fft(f32, allocator, input_f32, output_f32);

    // 使用 f64（更高精度）
    const input_f64 = try allocator.alloc(f64, N);
    defer allocator.free(input_f64);
    // ... 填充数据 ...
    const output_f64 = try allocator.alloc(std.math.Complex(f64), N);
    defer allocator.free(output_f64);
    try fft.fft(f64, allocator, input_f64, output_f64);

    // 就地 FFT（原地变换）
    var data = try allocator.alloc(std.math.Complex(f64), N);
    defer allocator.free(data);
    // ... 填充复数数据 ...
    try fft.fftInPlace(f64, allocator, data);
}
```

### 可复用 Plan

固定长度、需要反复变换时，用 `Plan` 预分配 twiddle/scratch：

```zig
var plan = try fft.Plan(f64).init(allocator, 1024);
defer plan.deinit();

var data: [1024]std.math.Complex(f64) = undefined;
// ... 填充 data ...
try plan.transform(&data);
```

`Plan` 覆盖 4^k、2·4^k、Bluestein 和混合基；前两者与 Bluestein 的 transform
不再分配。混合基只缓存 scratch。

`Plan` 持有内部 scratch，**不可重入、不能跨线程共享**。多线程分析多个音频流时，
每个 worker 自己 `init` 一个 Plan；`std.heap.smp_allocator` 这类线程安全 allocator
可以共享：

```zig
// 每个线程/音频流独立创建
var plan = try fft.Plan(f32).init(allocator, 1024);
defer plan.deinit();
```

### 实数 FFT Plan

逐帧音频处理用 `RealPlan`，复用打包缓冲和帧缓冲；400/512 等支持长度每帧零分配：

```zig
var rp = try fft.RealPlan(f32).init(allocator, 512);
defer rp.deinit();

var spectrum: [257]f32 = undefined;
try rp.powerSpectrum(frame, &spectrum, .magnitude);
```

`RealPlan` 同样不可重入；每个线程/流独立创建。

批量 4 帧时用 `powerSpectrumBatch`，512 点会走 4-lane SIMD：

```zig
var inputs: [4][]const f32 = .{ frame0, frame1, frame2, frame3 };
var spectra: [4 * 257]f32 = undefined;
try rp.powerSpectrumBatch(inputs, &spectra, .magnitude);
```

首次调用会惰性建立批量缓冲；之后每批零分配。512 点实测约 1.76×（相对 4 次
单帧）；400 点不满足 4 的幂条件，回退为 4 次单帧。

### 多线程与并行

- **没有内置线程池**：单次大 N 不会自动多线程。此前 4-worker 原型在 262144/1048576 点只有 1.17/1.12×，未接入。
- **无状态 API 可并发**：`fft`、`fftInPlace`、`fftR2C`、2D、STFT 等每次调用只使用调用方缓冲和传入 allocator；不同线程使用不同输入/输出、共享线程安全 allocator 时是安全的。
- **Plan / RealPlan 不可共享**：它们持有 scratch；每个线程或每个音频流独立 `init`。不要把同一个 Plan 传给多个 worker。
- 共享 allocator 推荐 `std.heap.smp_allocator`；测试用 allocator（如 `std.testing.allocator`）不适合跨线程并发。
- 批量 pow4 的 SIMD 是单线程内的 4-lane，不会自动占用多核。

示例：每个音频流一个 `RealPlan`：

```zig
fn worker(allocator: std.mem.Allocator, frames: []const []const f32) !void {
    var plan = try fft.RealPlan(f32).init(allocator, 512);
    defer plan.deinit();

    var spectrum: [257]f32 = undefined;
    for (frames) |frame| {
        try plan.powerSpectrum(frame, &spectrum, .magnitude);
        // ... 使用 spectrum；每个 worker 有自己的输出缓冲 ...
    }
}
```

### 2D / 实数 2D

```zig
var image: [4 * 8]f64 = undefined;
var spec: [4 * 5]std.math.Complex(f64) = undefined; // rows × (cols/2+1)
try fft.rfft2d(f64, allocator, &image, &spec, 4, 8);

var restored: [4 * 8]f64 = undefined;
try fft.irfft2d(f64, allocator, &spec, &restored, 4, 8);
```

复数 2D 用 `fft2d` / `ifft2d`，数据为行优先 `rows×cols`。

### STFT / ISTFT

```zig
var win: [256]f64 = undefined;
fft.window(f64, .hamming, &win);

const bins = 256 / 2 + 1;
const frames = 13;
var spec: [13 * bins]std.math.Complex(f64) = undefined;
try fft.stft(f64, allocator, input, &win, 256, 64, &spec);

var output: [1024]f64 = undefined;
_ = try fft.istft(f64, allocator, &spec, &win, 256, 64, &output);
```

默认 STFT 只处理完整窗口；`stftWithOptions(..., .{ .center = true })` 会在两侧各补
`n_fft/2` 个零。ISTFT 用窗平方和归一化。

### 泛型与 f32/f64 别名

推荐写法是显式传类型：

```zig
try fft.fft(f64, allocator, input, output);
try fft.fftInPlace(f32, allocator, data);
```

`fft_f64` / `fft_f32` / `fftInPlace_f64` / `fftInPlace_f32` /
`ifftInPlace_f64` / `ifftInPlace_f32` 是 0.x 的兼容别名，定义就是
`fft(f64)` 这类编译期特化，没有额外运行时开销。新代码建议用泛型形式；
需要固定精度时在调用方定义自己的别名即可。

2D、STFT、批量、`Plan` 等新 API **只提供泛型形式**，不再增加 per-type 别名，
避免 API 数量翻倍。`Complex` 仍是 `std.math.Complex(f64)` 的旧别名。

### 更多示例

查看 [examples/](examples/) 目录获取完整示例：

- [examples/f32_example.zig](examples/f32_example.zig) - f32 FFT 示例
- [examples/f64_example.zig](examples/f64_example.zig) - f64 FFT 示例
- [examples/comparison.zig](examples/comparison.zig) - f32 vs f64 性能对比

## 迁移指南与路线图

从旧版（v1.x，硬编码 f64）迁移到新版（v2.x，泛型）的步骤、已知缺陷与后续计划，见 [ROADMAP.md](ROADMAP.md)。

## 当前状态 / Current Status

- ✅ **CI 测试通过** - All tests passing on Zig 0.16 and 0.17
- ✅ **FFT 精度正确** - FFT accuracy verified with comprehensive tests (132/132 tests passing)
- ✅ **支持大数据** - 大尺寸、实数/复数、任意长度路径均有测试覆盖
- ✅ **性能优化** - ReleaseFast 下 Radix-4 比 Radix-2 快约 1.5–1.8×
- ✅ **全面测试** - Validation, performance, and edge case tests included

## 快速开始 / Quick Start

```bash
# 构建项目 / Build
zig build

# 运行测试 / Run tests
zig build test

# 格式化代码 / Format code
zig fmt build.zig src/
```

## 基准测试工具 / Benchmark Tool

项目内置基于 [zbench](https://github.com/hendriknielaender/zBench) 0.14 的基准测试工具。
`bench` step 只在 Zig 0.17+ 提供；库核心（`zig build` / `zig build test`）仍支持 0.16 与 0.17。

每个 benchmark 使用独立 context，输入数据和缓冲区在计时区外准备好；计时区只包含 FFT
调用本身（in-place 模式包含一次恢复输入的 memcpy）。

### 基本用法

```bash
# 全部默认尺寸（64,256,512,1000,1024,1200,2048,4096,8192,16384），f32+f64
zig build bench -Doptimize=ReleaseFast

# 只测一个尺寸/类型
zig build bench -Doptimize=ReleaseFast -Dbench-size=1024 -Dbench-type=f64

# 加入 DFT 参考（建议配合单尺寸）
zig build bench -Doptimize=ReleaseFast -Dbench-size=1024 -Dbench-dft=true

# 也可以直接运行已构建的二进制（支持 --size/--type/--with-dft）
zig build
zig-out/bin/bench --size=1024 --type=f64 --with-dft
```

### 构建选项

| 选项 | 说明 | 默认值 |
|------|------|--------|
| `-Dbench-size=N` | 只测这个 FFT 大小 | 十个默认尺寸 |
| `-Dbench-type=T` | `f32`、`f64` 或 `all` | `all` |
| `-Dbench-dft=true` | 加入 DFT 参考 | 关闭 |
| `-Doptimize=ReleaseFast` | 优化模式 | `Debug` |

`zig build bench -- --size=...` 不会把参数转发给 bench；请用上面的 `-Dbench-*` 选项，
或直接运行 `zig-out/bin/bench`。

### 二进制选项

| 选项 | 说明 | 默认值 |
|------|------|--------|
| `--size=N` | 只测这个 FFT 大小 | 十个默认尺寸 |
| `--type=T` | `f32`、`f64` 或 `all` | `all` |
| `--no-inplace` | 跳过 in-place FFT | 启用 |
| `--no-outofplace` | 跳过 out-of-place FFT | 启用 |
| `--with-dft` | 加入 DFT 参考（建议配合 `--size`） | 关闭 |
| `--help`, `-h` | 显示帮助 | |

### 输出示例

```text
I f64 1024    100000   1.256s         12.568us ± 4.757us   1303578372.998 81473648.312   (11.58us ... 481.48us)   11.767us  25.612us  35.797us
             -> 12568.48 ns/op, 81.474 MSamples/s, 4073.7 MFLOP/s
O f64 1024    100000   863.868ms      8.638us ± 2.645us    2844878271.917 118536594.663  (8.115us ... 163.321us)   8.37us    11.896us  16.188us
             -> 8638.68 ns/op, 118.537 MSamples/s, 5926.8 MFLOP/s
```

- **I / O / D**：In-Place、Out-of-Place、DFT reference。
- **runs / total time**：迭代次数与总耗时。
- **time/run (avg ± σ)**：单次耗时均值与标准差。
- **bytes/sec / items/sec**：zbench 按每次处理的字节数和样本数换算的吞吐。
- **`->` 行**：均值 ns/op、MSamples/s、MFLOP/s。FFT 按 `5N·log2(N)` 估算 FLOPs，
  DFT 按 `8N²` 估算。
- in-place 行包含一次恢复输入的 memcpy；out-of-place 行是公开的 `fft()`（实数输入）。

完整记录见 [BenchLog.txt](BenchLog.txt)；与 FFTW 的对比见 [PERFORMANCE.md](PERFORMANCE.md)。

### 更新性能跟踪文件

```bash
zig build bench -Doptimize=ReleaseFast > BenchLog.txt
```

## 功能特性 / Features

- ✅ Radix-2 FFT
- ✅ Radix-4 FFT（ReleaseFast 下比 Radix-2 快约 1.5–1.8×）
- ✅ 2/3/5/7 混合基 FFT（任意长度；无小因子时回退 Bluestein）
- ✅ 可复用 `Plan`（4^k / 2·4^k / Bluestein 的 transform 零分配）
- ✅ 可复用实数 `RealPlan`（幅度/功率谱、4 帧批量 SIMD、400/512 零分配、无 vDSP 依赖）
- ✅ 混合基 comptime 因子根 / `m==1` codelet
- ✅ 2D FFT / 实数 2D FFT、`fftShift`/`ifftShift`、Hann/Hamming/Blackman/Blackman-Harris/Kaiser 窗
- ✅ STFT/ISTFT（WOLA 重叠相加，可选 centering）
- ✅ 批量复数/实数 FFT（`fftBatch`/`ifftBatch`/`fftBatchReal`/`ifftBatchReal`），pow4 批量有 SIMD 路径
- ✅ Bluestein FFT（支持任意长度）
- ✅ 2·4^k 长度走 Radix-4/Radix-2 混合拆分
- ✅ 实数到复数 FFT / Real-to-complex FFT
- ✅ 逆 FFT / Inverse FFT
- ✅ 全面测试套件 / Comprehensive test suite (132 tests)

## 测试覆盖 / Test Coverage

### 正确性验证 / Correctness Validation

- Unit impulse response
- DC component
- Single frequency detection
- Parseval's theorem (energy conservation)
- FFT-IFFT round-trip (error < 1e-10)
- Linearity property
- Conjugate symmetry for real signals

### 性能测试 / Performance Tests

- Various sizes (64 to 16384 samples, see BenchLog.txt)
- Radix-2 vs Radix-4 comparison
- Large data handling
- Memory allocation patterns

### 边界情况 / Edge Cases

- Zero input, extreme values (1e-100 to 1e100)
- Complex input
- Non-power-of-2 sizes (3, 5, 6, 7, 9, 10, 12, 15, ...)
- Size 1 (identity transform)
- FFT vs DFT accuracy comparison

测试覆盖如上；运行 `zig build test`（132 个用例）。

## 兼容性 / Compatibility

- Zig 0.16.0 ✅
- Zig 0.17.0 ✅

## 技术说明

FFT 本身只是一个数学算法，它不关心信号的物理意义。
当我们对一个时域信号 `x(n)` 进行 FFT 得到频域结果 `X(k)` 时，`X(k)` 的幅度和功率与原始信号的采样点数 `N` 直接相关。为了使得频域结果（如幅度、功率）具有明确的物理意义，并且与采样点数 `N` 无关，我们必须进行归一化。

### 1. FFT 的数学定义与归一化因子的关系

理解归一化的关键在于回顾 DFT（离散傅里叶变换）的数学定义。FFT 只是 DFT 的一种快速算法，其数学基础是相同的。

**DFT 正变换（分析方程）：**

```
X(k) = sum_{n=0}^{N-1} x(n) * exp(-j * 2πkn / N)
```

**DFT 逆变换（合成方程）：**

```
x(n) = (1/N) * sum_{k=0}^{N-1} X(k) * exp(j * 2πkn / N)
```

注意，**归一化因子（通常是 `1/N`）可以放在正变换或逆变换中，也可以拆分开（如 `1/sqrt(N)` 放在两边）**。不同的软件库和教科书有不同的约定，这是混淆的主要来源。

### 2. 常见的归一化方法及其应用场景

以最常见的 `1/N` 归一化为例，详细说明几种方法。

假设我们有一个实数信号，例如一个幅度为 `A`，频率为 `f` 的单频余弦波：

```
x(n) = A * cos(2π f n / N)
```

它的 FFT 结果在正负频率处各有一个峰。


#### 方法一：幅度归一化 - 用于分析信号幅度

这是**最常用**的方法，目的是让频域谱线的幅度直接对应原始信号中该频率分量的**实际幅度**。

- **归一化因子：** `1 / N`
- **应用位置：** 对 FFT 计算出的**全部**复数结果 `X(k)` 进行缩放。

  ```
  X_normalized(k) = X(k) / N
  ```

- **结果解释：**
  - 对于**复数信号**的单边频谱，峰值处的 `|X(k)|` 就是该频率分量的幅度 `A`。
  - 对于**实数信号**，其能量会分布在正负频率两个点上。因此：
    - **双边频谱：** 在 `k=f` 和 `k=N-f` 处的两个峰，每个峰的幅度约为 `A/2`。归一化后，每个峰的 `|X(k)|` 约为 `A/2`。
    - **单边频谱：** 将正频率部分的幅度乘以 2（负频率部分被丢弃），这样在 `k=f` 处的峰值幅度就恢复为 `A`。

- **应用场景：**
  - 分析振动信号的位移、速度、加速度幅度。
  - 分析交流电压/电流的幅度。
  - 任何需要知道信号中各频率分量具体幅度的场合。

**示例：**
一个幅度为 0.8，频率为 50 Hz 的余弦波，做 `N=1024` 的 FFT。
- 未经归一化的 FFT 在 50Hz 和 (1024-50)Hz 处的峰值幅度约为 `~410`。
- 经过 `1/N` 归一化后，这两个峰的幅度变为 `~410 / 1024 ≈ 0.4`。
- 绘制单边频谱时，再将 50Hz 处的幅度乘以 2，得到 `0.8`，正好等于原始信号的幅度。

#### 方法二：功率归一化 - 用于分析信号功率

此方法用于还原信号的**功率**或**能量**。

- **归一化因子：** `1 / N` 用于线性功率，`1 / N^2` 用于功率谱密度。
- **常见形式：**
  1. **功率谱：** 先计算 FFT 结果的平方（得到功率），然后除以 `N`。

     ```
     P(k) = |X(k)|^2 / N
     ```

     或者，为了得到单边功率谱，在正频率部分还需要再乘以 2（负频率部分的功率被加到此）。

     ```
     P_single-sided(k) = 2 * |X(k)|^2 / N   (k=1,2,...,N/2-1)
     ```

     这样，`P(k)` 的数值就代表了该频率分量的功率。

  2. **功率谱密度：** 为了比较不同采样率下的功率，需要除以频率分辨率 `Δf = Fs / N`，其中 `Fs` 是采样频率。这使 PSD 的单位是 `V²/Hz`。

     ```
     PSD(k) = |X(k)|^2 / (N * Δf) = |X(k)|^2 * N / Fs
     ```

     （同样，单边 PSD 需要在正频率部分乘以 2）。

- **应用场景：**
  - 计算信号的总功率。
  - 在通信系统中分析信噪比。
  - 随机振动分析。

#### 方法三：能量归一化 - 用于分析暂态信号能量

根据帕塞瓦尔定理，时域的总能量等于频域的总能量。

- **定理：**

  ```
  sum_{n=0}^{N-1} |x(n)|^2 = (1/N) * sum_{k=0}^{N-1} |X(k)|^2
  ```

- **归一化方法：** 为了满足这个定理，通常的作法是在 FFT 之后除以 `N`，然后再计算平方。

  ```
  E = sum |x(n)|^2 = sum |X(k)|^2 / N
  ```

  可以看到，这与功率归一化中的功率谱公式是一致的。所以能量归一化可以看作是功率归一化在特定上下文下的另一种解释。

- **应用场景：**
  - 分析脉冲、冲击等暂态信号的总能量。

#### 方法四：对称归一化 (`1/sqrt(N)`)

这是一种在数学上很优雅的方法，它使正变换和逆变换在形式上完全对称。

- **正变换：**

  ```
  X(k) = (1/sqrt(N)) * sum_{n=0}^{N-1} x(n) * exp(-j * 2πkn / N)
  ```

- **逆变换：**

  ```
  x(n) = (1/sqrt(N)) * sum_{k=0}^{N-1} X(k) * exp(j * 2πkn / N)
  ```

- **特点：**
  - 它保持了时域和频域的“范数”（总能量）不变。
  - 但在工程实际中不如 `1/N` 直观，因为峰值幅度不再直接等于 `A`。
- **应用场景：**
  - 更多见于纯数学和物理领域的推导。

### 不同软件库的默认行为

了解你使用的工具库的默认行为至关重要：

- **MATLAB / Octave:**
  - `fft(x)` 函数**不做任何归一化**。你需要手动除以 `N` 来进行幅度归一化。
  - `ifft(X)` 函数会自动除以 `N`。所以 `ifft(fft(x))` 会得到原始信号 `x`。

- **Python (NumPy/SciPy):**
  - `numpy.fft.fft(x)` 和 MATLAB 一样，**不做任何归一化**。
  - `numpy.fft.ifft(X)` 会自动除以 `N`。

- **Python (SciPy.signal):**
  - `scipy.signal.spectrogram` 等函数通常提供 `scaling` 参数（如 `'density'` 或 `'spectrum'`）让你选择功率谱密度或功率谱归一化。

- **fft-zig**
  - **不做任何归一化**。

### 验证方法

可以用以下方法验证 FFT 正确性：

1. **Parseval 定理**: sum |x[n]|² = (1/N) * sum |X[k]|²
2. **单位冲激**: FFT([1,0,0,...,0]) = [1,1,1,...,1]
3. **单频正弦**: FFT(sin(2πk₀n/N)) 在 k=k₀ 处有峰值 N/2

## 贡献 / Contributing

- 代码使用 `zig fmt` 格式化 / Code formatted with `zig fmt`

## 许可 / License

MIT License - See [LICENSE](LICENSE) file for details
