# Standalone Heat-3D 7-Point Stencil

这是一个不依赖 PolyBench 或其他第三方库的 Heat-3D 串行基线。数值更新保留 PolyBench/C Heat-3D 原始浮点表达式和运算顺序，但数组、计时、参数解析和 checksum 使用简单的过程式 C++/POSIX 实现。源码不使用类、异常、模板容器、lambda、RAII 或 `std::chrono`。

## 实际问题

该算子描述三维物体内部随时间变化的热传导过程。例如一块金属内部存在局部高温区域，在没有外部热源的情况下，热量会从高温位置向周围低温位置扩散，最终使温度分布逐渐平滑。

假设材料均匀、各向同性，热扩散系数为常数，且物体内部没有热源，瞬态热传导方程可以写成：

```text
∂T/∂t = α ∇²T

       = α (∂²T/∂x² + ∂²T/∂y² + ∂²T/∂z²)
```

其中：

- `T(x,y,z,t)` 是空间位置 `(x,y,z)` 在时间 `t` 的温度；
- `α` 是材料的热扩散系数；
- `∇²T` 是温度场的三维 Laplacian，表示该点温度相对于周围温度的弯曲程度。

## 有限差分离散

将物体划分成均匀的三维网格，网格点记作 `(i,j,k)`。三个方向的网格间距都记为 `h`，时间步长记为 `Δt`。

空间二阶导数使用中心差分。例如 x 方向：

```text
∂²T/∂x² ≈ (T[i+1][j][k] - 2*T[i][j][k] + T[i-1][j][k]) / h²
```

y、z 方向采用相同形式。时间方向使用显式 Forward Euler：

```text
T_new = T_old + Δt * α * ∇²T_old
```

令无量纲系数：

```text
r = α * Δt / h²
```

当前算子固定使用 `r=0.125`，于是得到：

```text
T_new[i][j][k]
  = T_old[i][j][k]
  + 0.125 * (T_old[i+1][j][k] - 2*T_old[i][j][k] + T_old[i-1][j][k])
  + 0.125 * (T_old[i][j+1][k] - 2*T_old[i][j][k] + T_old[i][j-1][k])
  + 0.125 * (T_old[i][j][k+1] - 2*T_old[i][j][k] + T_old[i][j][k-1])
```

三维显式热扩散通常要求 `r <= 1/6` 才能保持数值稳定。当前 `r=1/8`，满足这一条件。

## 7-Point Stencil

计算一个内部网格点的新温度时，需要读取 1 个中心点，以及 x、y、z 三个方向上的 6 个面邻居，总计 7 个点，因此称为 3D 7-point stencil。代码中的单次更新保持未化简的三段二阶差分形式：

```text
destination(i,j,k)
  = 0.125 * (x_plus - 2*center + x_minus)
  + 0.125 * (y_plus - 2*center + y_minus)
  + 0.125 * (z_plus - 2*center + z_minus)
  + center
```

程序只更新 `1 <= i,j,k < N-1` 的内部网格点。索引为 `0` 和 `N-1` 的六个外表面不参与更新，因此构成固定温度边界。

## 当前算法

不能直接在原数组上原地更新，否则后计算的网格点可能读到本时间层已经修改的新值。程序使用两个连续数组 `A` 和 `B` 保存相邻时间层：

```text
A：当前温度场
B：下一温度场
```

每个配置中的 `tstep` 执行两次完整 sweep：

```text
A -> B
B -> A
```

对应伪代码为：

```text
for t = 0 .. TSTEPS-1
    遍历所有内部点 (i,j,k)
        B[i,j,k] = stencil(A, i, j, k)

    遍历所有内部点 (i,j,k)
        A[i,j,k] = stencil(B, i, j, k)
```

因此 `TSTEPS=500` 实际执行 1000 次 stencil sweep。一次 sweep 内的各输出点只读取源数组、写入自己的目标位置，彼此没有写冲突，可以进行空间并行；但前后 sweep 之间存在时间依赖，必须保持顺序。

数组按一维连续内存保存，线性索引为：

```text
index = (i*N + j)*N + k
```

其中 `k` 是连续维度。两个数组的起始地址按 4096 字节对齐，为后续与 Kokkos `LayoutRight` 实现进行性能对照提供一致的基础布局。

程序提供两种初始温度场：

- `polybench`：线性温度场，用于和原始 PolyBench 结果对照；
- `hotspot`：三维高斯热点，会产生明显的扩散过程，用于正确性验证。

## 构建

直接使用 Make：

```bash
make
```

或者使用 CMake：

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

也可以只使用一条编译命令：

```bash
c++ -O3 -DNDEBUG -std=c++17 -march=native heat3d_stencil.cpp -o heat3d_stencil
```

## 运行

```bash
./heat3d_stencil [N] [TSTEPS] [REPEATS] [polybench|hotspot]
```

默认值：

```text
N=120
TSTEPS=500
REPEATS=1
initialization=polybench
```

例如在 419 上测试更大的工作集：

```bash
./heat3d_stencil 256 100 5 hotspot
```

- `polybench` 保留原算例的线性初值，用于与原始程序对照。
- `hotspot` 使用确定性的高斯热点，适合检查 stencil 是否真的改变了数据。

程序在正式计时前还会自动运行一个 `N=9`、4 个 `tstep` 的非线性热点测试，并与独立的 `long double` 参考计算逐元素比较。`validation_max_error` 必须不大于 `1e-12`。

## 计时范围

只计时 `heat3d()` 中的 stencil sweep。以下操作均不计时：

- 对齐内存分配；
- 数组初始化；
- 约 32 MiB 的缓存扰动；
- 非线性参考验证；
- checksum；
- 内存释放。

缓存扰动发生在读取开始时间之前，与 PolyBench 的默认冷缓存策略一致。数组使用一块连续内存，最后一个维度 `k` 连续，起始地址按 4096 字节对齐。输出的 `million_updates_per_second` 使用全部 `2*TSTEPS` 次 sweep 计算。

## 数据规模

```
/* Define sample dataset sizes. */
#  ifdef MINI_DATASET
#   define TSTEPS 20
#   define N 10
#  endif

#  ifdef SMALL_DATASET
#   define TSTEPS 40
#   define N 20
#  endif

#  ifdef MEDIUM_DATASET
#   define TSTEPS 100
#   define N 40
#  endif

#  ifdef LARGE_DATASET
#   define TSTEPS 500
#   define N 120
#  endif

#  ifdef EXTRALARGE_DATASET
#   define TSTEPS 1000
#   define N 200
#  endif
```

## 运行测试
```
cc@MacBook-Air-3 heat-3d-stencil % ./bin/heat3d_stencil 200 1000 1 
N=200
tsteps=1000
sweeps=2000
repeats=1
initialization=polybench
validation_max_error=0
minimum_seconds=54.978599
average_seconds=54.978599
million_updates_per_second=282.378676
checksum=119800000.00000001
cc@MacBook-Air-3 heat-3d-stencil % ./bin/heat3d_stencil 200 1000 1 hotspot
N=200
tsteps=1000
sweeps=2000
repeats=1
initialization=hotspot
validation_max_error=0
minimum_seconds=55.800161
average_seconds=55.800161
million_updates_per_second=278.221133
checksum=61225.784859538799
cc@MacBook-Air-3 heat-3d-stencil % 
```
