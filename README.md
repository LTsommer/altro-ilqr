# AL-iLQR / ALTRO 轨迹优化实验实现

## 1. 项目简介

这个项目用 C++17 和 Eigen 推导、实现并优化车辆轨迹规划中的 ALTRO。核心问题是如何在满足车辆动力学和道路约束的同时，减少一次求解所需的计算量。

1. **AL-iLQR** 用增广拉格朗日处理约束，在内层通过 Riccati 反向递推和闭环前向积分优化轨迹。
2. **ALTRO 精修（polishing）** 在轨迹接近可行时，对激活约束做投影修正。项目保留了推导、不同线性求解方法的对照以及历次耗时优化记录。

项目最初配套于知乎文章[《一种 AL-iLQR 的框架实现和应用》](https://zhuanlan.zhihu.com/p/703259867)。当前实现位于 [optimizer/altro](optimizer/altro/)，`alilqr/` 保留早期快照。

> [!NOTE]
> 这是研究原型。示例道路和障碍物由代码生成，代价项、权重和部分约束参数由 [配置文件](config/) 控制。结果仅反映相应场景和测量环境。

[看轨迹](#results) · [快速开始](#quickstart) · [工程架构](#architecture) · [车辆建模](#model) · [AL-iLQR](#al) · [ALTRO](#polishing) · [官方 HPIPM 对照](#comparison) · [历史优化记录](#history) · [配置](#config)

## 2. 主要特性

`examples/` 中有两个车辆轨迹优化示例：

| 目标 | 入口 | 状态与控制 | 离散变量 |
| --- | --- | --- | --- |
| 曲率平滑与道路边界约束 | `examples/curvature_smoothing.cpp` | $x=[p_x,p_y,\theta,\kappa,\dot\kappa]$ <br> $u=[\ddot\kappa]$ | 弧长 $ds$ |
| 横纵向耦合的轨迹优化 | `examples/motion_planning.cpp` | $x=[p_x,p_y,\theta,\kappa,v,a]$ <br> $u=[j,\dot\kappa]$ | 时间 $dt$ |

后一个模型覆盖了 jerk、曲率变化率、速度、加速度、向心加速度/jerk、航向误差以及道路安全距离等常见车辆规划项。位置积分使用 10 点 Gauss–Legendre 积分，以减小简单欧拉积分对曲线段的累计误差。

- 同一条 AL-iLQR 轨迹可以继续做精修。比较精修前后时，同时看约束违反量和动力学残差，避免把无法由车辆模型执行的状态序列当作改进。
- 精修支持 Riccati、Eigen SparseLU 和 QDLDL。切换后端时可保持车辆问题和输入不变。
- 横纵向示例提供 9 个场景。使用同一评价器对比 ALTRO 与 [SQP + 官方 HPIPM](optimizer/sqp/README.md)，检查目标函数、可行性、轨迹和耗时。

<a id="results"></a>

## 3. 优化效果展示

### 3.1 横纵向耦合轨迹可视化

下图取自[早期优化实验](#history)。车辆在进入窄道前减速，同一个时间点对应的道路位置随之改变。若仍按原时间索引取边界，就可能在错误的位置施加约束。

![横纵向耦合示例的两处绕障与弯道轨迹对比](docs/images/mp_obstacles.png)

![横纵向耦合示例：车身与道路边界，优化前后](docs/images/mp_lateral_before_after.png)

上图中色带是 2 m 宽的车身，深色线是道路边界，浅灰是障碍物收窄处。优化前的约束按时间步取边界，车在纵向上落后参考 2～9 m，用的是别处的边界，所以车身在 s≈51 m 处越出边界 0.61 m；优化后边界按车的实际位置选取，车身始终在边界内。

![横纵向耦合示例：速度与按位置的限速](docs/images/mp_speed_limit.png)

优化后在窄路处按横向可用宽度限速，目标速度也按前方限速提前规划，车在进入窄路前减速，而不是先加速再急刹。

### 3.2 ALTRO 与官方 HPIPM 轨迹对比

以下新图使用[第 9 章](#comparison)的同批数据。蓝色为 ALTRO，橙色为 SQP + 官方 HPIPM。三张俯视图均使用自适应权重，位置按相同时间点配对。

![默认场景的道路、障碍物与两条求解轨迹](docs/figures/trajectory_default.png)

`default` 中，终点相距约 0.86 m，全程最大横向差仅 4.34 cm。看两条路径是否重合，还要看车辆何时到达同一位置。

![交替收窄场景下两条轨迹的局部差异](docs/figures/trajectory_alternating.png)

`alternating` 中，最大位置差只有 0.18 m，最大横向差却有 8.26 cm。这个场景更适合看两种解如何分配横向空间。

![尾段障碍物场景的全局和局部轨迹](docs/figures/trajectory_tail.png)

### 3.3 求解耗时

**ALTRO 独立示例实测（2026-12-16）。** 在 Apple M1 Pro 上使用 GCC 14 Release 构建的程序，按[第 4.3 节](#43-运行-altro)运行。两个示例各预热 1 次，再交替运行各 31 次，取程序报告的求解总耗时中位数，包含 AL-iLQR 和 Riccati 精修。

| 示例 | ALTRO 求解耗时中位数 |
|---|---:|
| 横纵向耦合（`mp`，`default` 场景，自适应权重） | **6.174 ms** |
| 曲率平滑（`alilqr`） | **0.549 ms** |

**多场景对照实验。** 下图汇总另一批测试，覆盖 9 个场景和 2 套权重。

![九场景固定与自适应权重下的求解耗时中位数](docs/figures/solver_timing.png)

在同一横纵向耦合问题上，**ALTRO 的分组中位耗时平均为 4.59 ms，SQP + 官方 HPIPM 为 6.46 ms**。ALTRO 在 18 组中有 16 组更快。两套权重下都是 `slow` 场景由 SQP 更快。

[对比入口](examples/solver_comparison.cpp) 让两种方法使用相同的车辆模型、初始控制、道路边界和权重模式。ALTRO 计入 AL-iLQR 和 Riccati 精修，另一侧计入本项目的 SQP 外循环、QP 构造、官方 HPIPM 求解和线搜索。两侧都排除独立复核和文件写入。详见 [SQP 与 HPIPM 的实现及计时口径](optimizer/sqp/README.md)。

| 场景分组 | ALTRO（ms） | SQP + 官方 HPIPM（ms） | ALTRO 耗时降低 |
|---|---:|---:|---:|
| 自适应权重 | 4.65 | 6.24 | 25.4% |
| 固定权重 | 4.52 | 6.68 | 32.3% |
| 全部 | 4.59 | 6.46 | 29.0% |

### 3.4 最终代价与约束违反量

![各组原始目标函数相对差异和最大约束违反量](docs/figures/solver_accuracy.png)

**求解质量。** 用独立评价器按相同口径复算最终轨迹。下表中违反量取各组最终解的最大值，几何检查按运行次数统计。

| 指标 | ALTRO | SQP + 官方 HPIPM |
|---|---:|---:|
| 原始目标函数值更低的组数 | 1/18 | 17/18 |
| 最大不等式约束违反量 | 9.11e-7 | 1.16e-7 |
| 最大动力学残差 | 0 | 0 |
| 车身扫掠几何检查通过 | 360/360 | 360/360 |
| 返回 `ok` | 360/360 | 340/360 |

以同组 ALTRO 的原始目标函数值为基准，SQP 的相对降幅平均为 0.94%。固定权重的 `left` 场景中，SQP 的 20 次结果均为 `feasible_stalled`，满足可行性阈值但线搜索停滞。表中保留了这些结果。两侧的 `ok` 由各自停止条件判定，不能据此判断是否找到了相同的局部最优解。

### 3.5 速度、加速度、jerk 与曲率

以 `tail` 的自适应权重实验为例。将同一时刻的位置差 $p_{SQP}-p_{ALTRO}$ 投影到 ALTRO 的车头方向和左法向。正值分别表示 SQP 车辆在前方和左侧。这衡量同一时刻的相对位置，不能直接当作同一道路里程上的路径偏差。

![tail 场景的同刻纵向与横向差](docs/figures/trajectory_difference.png)

纵向差绝对值在 6.8 s 达到峰值，车心距离在第 35 步（7.0 s）达到峰值 1.58 m。此时 SQP 车辆沿 ALTRO 车头方向落后约 1.58 m，横向只差约 4.2 cm。全程最大横向差 12.29 cm 出现在 8.4 s。

![tail 场景的速度、加速度与纵向 jerk](docs/figures/velocity_comparison.png)

![tail 场景的曲率、曲率变化率、横向加速度和横向 jerk](docs/figures/lateral_comparison.png)

沿轨迹折线累计，ALTRO 行驶 59.36 m，SQP 行驶 58.06 m。横向 jerk 绝对峰值分别为 2.17 和 1.72 m/s³。该组实验中，ALTRO 行驶得更远，SQP 的横向 jerk 峰值更低。舒适性还取决于峰值持续时间、其他方向的加速度和权重选择。

<a id="quickstart"></a>

## 4. 快速开始

### 4.1 环境依赖

从根目录配置工程需要以下依赖。

- CMake 3.24 或更高版本；
- 支持 C++17 的编译器；
- Eigen 不需要另外安装，CMake 直接使用随仓库提交的 `third_party/eigen`（3.4.0，纯头文件）。

两个示例静态链接 `third_party/qdldl`（0.1.9），随 CMake 一起构建。示例运行后导出 CSV，画图需要 Python 3 和 Matplotlib，投影 benchmark 只需要 Python 3 标准库。

若想换用别的 Eigen 版本，可在配置时传入 `-DEIGEN3_INCLUDE_DIR=/path/to/eigen`（该目录下要有 `Eigen/Dense`）。

编译器还需支持浮点 `std::from_chars`。首次配置会下载并校验 BLASFEO 和 HPIPM 0.1.4。离线构建见 [SQP 说明](optimizer/sqp/README.md)。

### 4.2 一键编译

在仓库根目录执行：

```bash
./build.sh
```

[脚本](build.sh) 优先使用本机 `release` 预设，未定义时使用仓库自带的 `default`。两者都使用 Release 和 6 个并行任务。下面的命令在同一个 Bash 会话中执行，先选中与脚本一致的预设：

```bash
preset=default
if cmake --list-presets=configure | grep -Eq '^[[:space:]]*"release"([[:space:]]|$)'; then
    preset=release
fi
bin="build/$preset/bin"
```

如需指定本机编译器，可在首次运行脚本前设置 `CXX`，例如 `CXX=g++-14 ./build.sh`。也可以在不入库的 `CMakeUserPresets.json` 中继承 `default`，定义本机的配置、构建和测试预设。每套配置使用独立的 `build/<预设名>` 目录。

不用预设时，根目录的单配置构建默认使用 Release，可通过 `-DCMAKE_BUILD_TYPE=Debug` 覆盖。

### 4.3 运行 ALTRO

```bash
mkdir -p out
"$bin/mp" out --scenario default --weights adaptive --summary
"$bin/alilqr" out --summary
```

`mp` 运行横纵向耦合模型，`alilqr` 运行曲率平滑模型。两个示例都可以执行 ALTRO 精修。输出目录与程序目录相互独立。

### 4.4 运行官方 HPIPM 对照

```bash
"$bin/sqp_mp" altro    default adaptive out/altro
"$bin/sqp_mp" official default adaptive out/official
```

两条命令都使用统一对比入口。先读 `metrics.csv` 的 `status`、`violation` 和 `geometry`，再比较 `cost` 和 `ms`。`trajectory.csv` 包含逐时刻的状态与控制。

### 4.5 运行测试

```bash
ctest --preset "$preset"
```

### 4.6 复现 benchmark

```bash
python3 -B benchmark/altro_vs_hpipm/run_benchmark.py "$bin/sqp_mp" build/bench --repeats 20
```

脚本会运行全部四种后端。按 `scenario` 和 `weights` 配对 `build/bench/summary.csv` 中的 `altro` 和 `official` 行。逐次结果见 `runs.csv`，每组保留首轮的轨迹和非计时指标。

### 4.7 绘制轨迹

`alilqr` 和 `mp` 运行结束后各写出轨迹 CSV（`*_trajectory.csv`）和道路 CSV（`*_road.csv`）。`mp` 还导出 `mp_path_validation.json`，包含 Step 4 使用的场景、校验结果及最近点。默认写到当前目录，也可以把输出目录作为第一个参数传入（目录需已存在）。导出在求解计时之外，不影响打印的耗时。

```bash
python3 scripts/plot_results.py alilqr --dir out
python3 scripts/plot_results.py mp --dir out --save out/figs
```

`mp` 绘图会读取同次运行的校验 JSON，额外生成 `mp_clearance.png`。绿色表示半径圆沿路径折线的扫掠区域，橙色表示障碍物。图上标注校验结果和最近位置，净距为路径中心到场景对象的距离减去车辆半径。已有的 CSV 可继续生成原来的轨迹图和状态图。

| 文件 | 列 |
| --- | --- |
| `alilqr_trajectory.csv` | `s`、`ref_yaw`、`x`、`y`、`theta`、`kappa`、`dkappa`、`ddkappa` |
| `alilqr_road.csv` | `centerline_x/y`、`left_x/y`、`right_x/y` |
| `mp_trajectory.csv` | `t`、`ref_yaw`、`ref_v`、`x`、`y`、`theta`、`kappa`、`v`、`a`、`jerk`、`dkappa` |
| `mp_road.csv` | `ref_x/y`、`left_x/y`、`right_x/y` |

同一个文件里各列长度可以不同（例如参考线点数多于边界点数），较短的列末尾留空。

轨迹列 `theta` 是 $[-\pi, \pi)$ 内的航向主值，跨过区间端点时数值会跳变。

<a id="architecture"></a>

## 5. 工程架构

### 5.1 目录结构

```text
.
├── optimizer/
│   ├── common/                     # OCP 接口、代价与约束聚合
│   ├── altro/                      # AL-iLQR 与 polishing
│   ├── sqp/                        # SQP 迭代和 QP 构造
│   └── qp/                         # OCP-QP、官方 HPIPM 适配和自研内点法
├── motion_planning/                # 车辆模型、代价、约束和自适应权重
├── common/                         # 数值积分、几何、坐标变换与通用工具
├── config/                         # 示例的默认配置
├── examples/                       # 示例入口、场景与求解器对比
├── tests/                          # 单元测试和回归测试
├── scripts/                        # 代码格式化与结果绘图
├── benchmark/altro_vs_hpipm/       # 同一场景下的求解器对比
├── benchmark/projection/              # 两个示例的实际 polishing 耗时与残差
├── benchmark/ldl_eigen_vs_qdldl/      # Eigen 与 QDLDL 的稀疏 LDLᵀ 耗时对比
├── third_party/                       # 随仓库提交的 Eigen 3.4.0 头文件和 QDLDL 0.1.9 源码
└── alilqr/                            # 早期 AL-iLQR / ALTRO 实现快照
```

### 5.2 模块依赖

```mermaid
flowchart TD
    MP[mp / alilqr] --> A[altro_solver]
    MP --> P[motion_planning]
    C[sqp_mp] --> A
    C --> S[motion_sqp]
    S --> P
    S --> Q[qp_backends]
    A --> R[projection_solver]
    A --> O[optimizer_common]
    P --> O
    O --> B[planning_common]
    R --> D[QDLDL]
    Q --> H[HPIPM / BLASFEO]
```

### 5.3 公共优化问题接口

- [BuildMotionProblem](motion_planning/build_motion_problem.hpp) 组装车辆问题，ALTRO 和 SQP 共享问题定义。两套求解器分别链接到 [对比程序](examples/solver_comparison.cpp)，SQP 库不依赖 ALTRO。
- [ModelBase](optimizer/common/model.h) 定义离散动力学 $f(x_k,u_k)$ 及其对状态、控制的 Jacobian；
- `CostFunc` 定义运行代价或终端代价，以及一阶、二阶导数；
- `Constraint` 描述单个约束，`ConstraintValue` 保存每个离散节点对应的约束值、拉格朗日乘子 $\lambda$ 和罚因子 $\mu$；
- `CostUnion` 汇总代价与约束的值、梯度、Hessian，并向求解器暴露终端 cost-to-go；
- `ALILQRSolver` 完成 rollout、线性化、Riccati 反向递推、正则化与线搜索；每轮外循环开始时可按当前轨迹重新选取参考点、航向和边界（`set_update_config`）；
- `ALTROSolver` 先调用 `ALILQRSolver`，违反量足够小时再在其解上执行 polishing（active-set 投影）。

### 5.4 求解器数据流

```mermaid
flowchart TD
    A[组装问题和初始控制] --> B[非线性前向积分]
    B --> C[外层匹配道路与参考]
    C --> D[计算导数]
    D --> E[反向递推]
    E --> F[闭环线搜索]
    F -->|全部拒绝且可重试| E
    F -->|接受并继续内层| D
    F -->|内层结束| G[复核已接受轨迹]
    G -->|需要下一轮| H[更新乘子与罚因子]
    H --> C
    G -->|AL 结束| I{满足精修触发条件}
    I -->|是| J[投影并重新积分]
    I -->|否| K[保留 AL 轨迹]
    J --> L[复核与导出]
    K --> L
```

<a id="model"></a>

## 6. 车辆轨迹优化问题建模

### 6.1 离散最优控制问题

对于长度为 $N$ 的轨迹，求解器优化控制序列 $u_{0:N-1}$，状态由动力学前向展开：

$$
\begin{aligned}
\min_{x_{0:N},u_{0:N-1}}\quad
& \ell_N(x_N) + \sum_{k=0}^{N-1}\ell_k(x_k,u_k) \\
\text{s.t.}\quad
& x_{k+1}=f_k(x_k,u_k),\\
& h_k(x_k,u_k)=0,\\
& g_k(x_k,u_k)\le0.
\end{aligned}
$$

代码采用 single-shooting 形式：给定初始状态与控制初值后，每次前向 rollout 都通过 `ModelBase::ForwardCalculation` 重新生成整条状态轨迹，因此动力学约束始终由前向积分强制满足。

### 6.2 状态与控制变量

两种模型都从固定初始状态出发。曲率平滑沿路程离散，曲率导数按弧长计算；横纵向模型按时间离散，曲率变化率按秒计算。二者的控制量和单位不能直接互换。

### 6.3 曲率平滑模型

`motion_planning/model/smooth_kappa_model.h` 实现 `SmoothKappaModel`。以弧长 $ds$ 为步长，状态和控制为：

$$
x=[p_x,p_y,\theta,\kappa,\dot\kappa],\qquad u=[\ddot\kappa].
$$

其离散更新为：

$$
\begin{aligned}
p_x^+ &= p_x+\cos\theta\,ds,\\
p_y^+ &= p_y+\sin\theta\,ds,\\
\theta^+ &= \theta+\kappa ds+\tfrac12\dot\kappa ds^2+\tfrac16\ddot\kappa ds^3,\\
\kappa^+ &= \kappa+\dot\kappa ds+\tfrac12\ddot\kappa ds^2,\\
\dot\kappa^+ &= \dot\kappa+\ddot\kappa ds.
\end{aligned}
$$

`examples/curvature_smoothing.cpp` 使用该模型，将参考线转到 Frenet 坐标，构造道路边界及安全距离，并注册以下代价与约束：

- 代价：横向偏移、曲率、横向舒适性、到边界的舒适距离（软约束，0.3 m）；
- 约束：道路边界最小安全距离（硬约束，0.1 m）、控制量、航向跟踪、曲率上/下界。

安全余量分两层：最小距离是硬约束（安全底线），舒适距离是软约束（宽处保持、窄处让步），这样窄路处不需要按场景手调余量。

### 6.4 横纵向耦合模型

`motion_planning/model/mix_model.h` 的 `MixModel` 使用：

$$
x=[p_x,p_y,\theta,\kappa,v,a],\qquad u=[j,\dot\kappa].
$$

在一个步长内保持 jerk 和曲率变化率不变。时刻 $\tau$ 的速度为 $v+a\tau+j\tau^2/2$，曲率为 $\kappa+\dot\kappa\tau$。两者的乘积给出航向角速度。

### 6.5 车辆动力学与数值积分

两个模型都把状态航向存为 $[-\pi, \pi)$ 主值。初始航向和单步物理转角须为有限数，绝对值不得超过 1024 rad。模型在生成状态和调用位置积分前执行这个数值契约。航向约束和反馈使用有符号最短角差。

位置变化由速度和航向的积分给出；实现使用 `common/calculus.h` 中的 10 点 Gauss–Legendre 公式计算 $\Delta p_x$ 和 $\Delta p_y$。积分使用步首航向和实际步内转角，并在生成三角函数的参数时取主值。正向积分在中点航向的坐标系里把对称的节点两两配对（`IntegratePlanarPosition`），与逐点求和等价，三角函数求值更少。`JacobianX` / `JacobianU` 中 $p_x$、 $p_y$ 两行对同一组积分节点精确求导（经局部末端航向和 $v_{k+1}$ 链式传递到 $\kappa$、 $a$ 和控制量），与正向积分保持一致。`examples/motion_planning.cpp` 在此基础上注册向心加速度、向心 jerk、曲率变化率、纵向 jerk、参考线偏移、目标速度和到边界的舒适距离等代价，并加入相应的动力学和道路安全约束。此外：

### 6.6 目标函数

[默认配置](config/mp.conf) 将代价拆成跟踪、平顺性、边界舒适距离和终端目标。横向偏差沿道路法向计算；航向和目标速度影响跟踪；jerk、曲率变化率、向心加速度和向心 jerk 约束运动的平顺性。终端横向偏差和进度项共同影响终点位置。

横向加速度和 jerk 分别为 $a_y=v^2\kappa$、$j_y=2va\kappa+v^2\dot\kappa$。同样的曲率变化率在高速下会带来更大的横向 jerk。终端没有控制量，比较 jerk 时只使用前 49 个控制步。

### 6.7 约束条件

`mp.conf` 中的 `constraints` 选择加速度、jerk、曲率、向心加速度、向心 jerk、道路安全距离、速度上下界和位置限速。舒适距离进入代价，最小安全距离进入约束。最终还需独立检查相邻采样点之间的车身扫掠。

- **边界跟随车辆位置**：求解时开启 `set_update_config(true)`，每轮外循环开始时把每个状态投影到参考线，按实际位置选取参考点、参考航向和边界段（而不是按时间步固定）；
- **窄处降速**：`SpeedLimitBySConstraint` 约束 $v\le v_{lim}(s)$， $s$ 由车的位置投影得到。 $v_{lim}=3+10\times w_{free}$（m/s， $w_{free}$ 为横向可用宽度），且不低于从初速按 1.5 m/s² 减速能达到的速度；
- **目标速度曲线**：对限速做反向传递（按减速能力），再从初速正向模拟，得到满足前方限速的逐时刻目标速度；

### 6.8 自适应权重

横纵向耦合示例的 `--weights` 支持三种模式。`fixed` 使用基础权重；`local` 根据道路剩余宽度和曲率调节横向偏差、曲率变化率的权重，低速起步时还会降低纵向 jerk 权重；`adaptive` 在此基础上，对初始累计代价超过 240000 的单项按比例缩权一次。AL 外层按最新轨迹匹配道路倍率，内层 iLQR 线搜索期间保持不变。详见[调权实验](examples/scenarios/README.md)。

有效权重为 $w_{i,t}=w_i\alpha_{i,t}\beta_i$。局部倍率 $\alpha$ 随匹配位置或起步速度确定；初始缩放 $\beta_i$ 只在该项初始累计代价 $J_i^{(0)}>240000$ 时取 $240000/J_i^{(0)}$，其余取 1。

| [调权规则](motion_planning/adaptive_weight.cpp) | 输入 | 倍率 |
|---|---|---|
| 横向偏差 | 剩余宽度 0.2、0.6、1.0、1.4 m | 0.1、0.5、0.8、1 |
| 曲率变化率 | 道路曲率绝对值 0.02、0.08 m⁻¹ | 1、0.5 |
| 纵向 jerk | 初速低于 0.5 m/s | 全时域 0.5，否则 1 |

前两行按分段线性插值，区间外保持端点值。`sqp_mp` 对照入口仅接受 `fixed` 和 `adaptive`。

### 6.9 初始轨迹生成

[初始化函数](motion_planning/build_motion_problem.hpp) 用前方道路曲率、横向误差和航向误差算出目标曲率，再换算成曲率变化率。纵向先按弯道允许的横向加速度限制目标车速，再计算加速度指令和 jerk，逐步限幅并积分。ALTRO 与 SQP 从相同的初始控制出发。

<a id="al"></a>

## 7. AL-iLQR 数学推导与实现

### 7.1 iLQR 基本原理

内层固定乘子、罚因子和当前道路匹配。给定标称轨迹，先反向求出每一时刻的局部控制律，再从真实初始状态正向积分验证。外层通过更新乘子和罚因子，让下一轮更重视尚未满足的约束。下面先写单次内层迭代，阶段代价 $\ell$ 包含本轮的增广项。

### 7.2 动力学线性化

iLQR 在当前标称轨迹 $(\bar{x}_k,\bar{u}_k)$ 附近保留动力学的一阶项：

$$
\delta x_{k+1}\approx f_{x,k}\delta x_k+f_{u,k}\delta u_k,
$$

$A_k=f_{x,k}$ 和 $B_k=f_{u,k}$ 均在标称轨迹上计算。初始状态固定，$\delta x_0=0$。即便只改第一步控制，也会通过 $B_0$ 和后续各步的 $A_k$ 影响整段轨迹。

### 7.3 目标函数二次近似

令 $d=[\delta x;\delta u]$。用局部二次模型近似阶段代价：

$$
\ell(\bar z+d)\approx\ell(\bar z)+\ell_z^T d+\tfrac12 d^T\ell_{zz}d.
$$

将线性化的下一步状态代入后续价值函数 $V'$，得到 $Q=\ell+V'$。下文的撇号表示下一时刻，$Q_{ux}$ 表示控制与状态的交叉项。

### 7.4 Backward Pass

从终端代价的梯度和 Hessian 开始向前递推。实现保留动力学的一阶导数，忽略完整 DDP 中的动力学二阶项。

$$
\begin{aligned}
Q_u &= \ell_u+f_u^T V_x',\\
Q_{uu} &= \ell_{uu}+f_u^T V_{xx}'f_u,\\
Q_{ux} &= \ell_{ux}+f_u^T V_{xx}'f_x.
\end{aligned}
$$

求得前馈与反馈增益：

$$
k=-Q_{uu}^{-1}Q_u,\qquad K=-Q_{uu}^{-1}Q_{ux}.
$$

这里的 $k$ 是前馈向量，$K$ 是反馈矩阵。把 $\delta u=k+K\delta x$ 代回局部二次函数，按 $\delta x$ 的次数收集系数：

$$
\begin{aligned}
V_x &= Q_x+K^T Q_{uu}k+K^T Q_u+Q_{ux}^T k,\\
V_{xx} &= Q_{xx}+K^T Q_{uu}K+K^T Q_{ux}+Q_{ux}^T K.
\end{aligned}
$$

[BackwardProcess](optimizer/altro/alilqr_solver.cpp) 每步对 $V_{xx}$ 做对称化。增益求解使用正则化后的控制块，回代与预测下降量使用原始 $Q_{uu}$。

### 7.5 Forward Pass

在前向阶段，控制更新为：

$$
u_k^{\mathrm{new}}=u_k+\alpha k_k+K_k(x_k^{\mathrm{new}}-\bar{x}_k).
$$

其中 $\alpha$ 通过 line search 从 1 开始逐步折半；实际下降量与预测下降量之比满足阈值时接受该步。为缓解 $Q_{uu}$ 非正定或病态问题，代码以 $Q_{uu}+\rho I$ 进行 Levenberg–Marquardt 风格正则化，并依据 line search 成败调整 $\rho$。

第 0 步的状态差为零，因此只有前馈项起作用。从第 1 步起，反馈项会修正前面控制变化累积出的状态偏差。只有前馈项乘步长，航向误差使用最短角差。

### 7.6 正则化与正定性检查

实现用 $R=Q_{uu}+\rho I$ 求增益。仅检查可逆性会漏掉负曲率方向，例如 $\operatorname{diag}(-1,-1)$ 的行列式为正，但局部二次函数在该点沿两个控制方向都向下弯曲。

对当前一维或二维控制，检查 $S=(R+R^T)/2$。要求首个对角元为正，行列式有限且大于 $10^{-6}$。若有任一步失败，就增大 $\rho$ 并从终端重新递推，因为后续各步的增益和价值 Hessian 也会改变。正则化系数范围为 $[10^{-8},10^8]$，调整因子为 1.6。

### 7.7 Line Search

将反向递推中各步的线性、二次贡献分别累加：

$$
dV_0=\sum_t k_t^T Q_{u,t},\qquad
dV_1=\tfrac12\sum_t k_t^T Q_{uu,t}k_t.
$$

试探步长 $\alpha$ 的预测下降量为 $-\alpha(dV_0+\alpha dV_1)$。实际下降量取旧增广代价减去试探轨迹的增广代价。预测值为正时，二者比值须大于 $10^{-8}$；否则以实际下降量的符号判定。非有限试探直接拒绝。

[ForwardProcess](optimizer/altro/alilqr_solver.cpp) 从 1 开始折半，最多试 20 次。接受后同时替换状态和控制，并降低正则化。全部失败时保留旧轨迹、增大正则化；若仍有迭代预算，则复用导数并重新执行 Backward。

### 7.8 增广拉格朗日

对某个约束残差 $c(x,u)$，增广拉格朗日项采用：

$$
\mathcal{L}_A=\ell(x,u)+\lambda c(x,u)+\frac{1}{2}\mu c(x,u)^2.
$$

因此在一阶近似中，约束会加入：

$$
\nabla c^T(\lambda+\mu c),
$$

在 Gauss–Newton 二阶近似中，加入：

$$
\mu\nabla c^T\nabla c.
$$

`ConstraintValue` 为每个节点单独保存 $\lambda_k$ 与 $\mu_k$。乘子更新遵循：

$$
\lambda^+ =
\begin{cases}
\lambda+\mu c, & c\in\mathcal{E},\\
\max(0,\lambda+\mu c), & c\in\mathcal{I},
\end{cases}
$$

其中 $\mathcal{E}$ 与 $\mathcal{I}$ 分别表示等式与不等式约束。实现中的 `OneSideCost` / `OneSideQuadraticCost` 负责将单侧约束转换为适合惩罚的残差形式。

[ConstraintValue](optimizer/common/constraint_definition/constraint_values.hpp) 按节点保存乘子和罚因子。默认罚因子每轮放大 10 倍，上限为 $10^8$。$\mu$ 增强约束惩罚，$\rho$ 稳定反向递推，两者的更新条件不同。

### 7.9 收敛条件与失败处理

记 $s=\max(1,|J_{AL}|)$。以下阈值见 [ALILQRSolver](optimizer/altro/alilqr_solver.cpp)。

| 层次 | 判定与后续处理 |
|---|---|
| 内层，每轮最多 20 次 | 全步预测下降量非负且小于 $10^{-7}s$，或接受步的实际下降量小于 $10^{-6}s$ 时结束内层 |
| 外层，最多 10 轮 | 在已接受轨迹上复核约束。最大违反量小于 $10^{-2}$ 时返回 `OCPSolved` |
| 正则化失败 | 若内层失败且约束未达到上述容差，返回 `RegularizationFailed` |
| 罚因子达到上限 | 若违反量仍在改善，可以继续更新乘子。达到上限且进展停滞才按该条件退出 |

结束时按最终位置复核边界。AL 内部退出状态、精修状态和几何检查分别回答三个问题，读取结果时应分开看。

<a id="polishing"></a>

## 8. ALTRO 数学推导与实现

### 8.1 Solution Polishing

`ALTROSolver` 先运行 AL-iLQR；当其最大违反量小于阈值（默认 0.1，`set_projection_trigger` 可调）时，再把轨迹投影到当前生效的约束上，并用代价 Hessian 加权。它的目的不是继续大幅降低代价，而是在保持局部最优解质量的同时把最终违反量降到很小。从离可行域很远的点出发，线性化不可靠，所以不满足阈值时不投影。

例如 AL 阶段的最大违反量为 0.003，已经满足 $10^{-2}$ 的外层容差，但仍高于投影容差 $10^{-6}$。这时可在原轨迹附近寻找尽量小的修正。

### 8.2 Active Set

等式始终参与。对 $g_i\leq 0$ 的不等式，使用 [RawConstraints](optimizer/common/constraint_definition/constraint.hpp) 提供的原始子约束值和梯度。若只保留铰链残差 $w\max(g_i,0)$，可行侧的梯度为零，无法预测一步后是否越界。

- **预测式**。`mp` 和统一对比入口默认采用此策略。先对已违反的行求解，对可行候选计算 $g_i+\nabla g_i^T\delta z$。预测越界则加入工作集，回到可行侧则释放。按数值误差留出容差，工作集变化后最多重求解 8 次，并检测循环。见 [PredictActiveRows](optimizer/altro/polished_altro/projection_active_set.h)。
- **固定距离**。`SetActiveTolerance` 切换到该模式。用 $-g_i/\max(\lVert\nabla g_i\rVert,10^{-12})$ 估计可行侧到边界的一阶距离。已违反的行使用原残差，未违反但距离小于阈值的行使用零残差，限制修正方向。类的初始距离阈值为 0.05，可用 `mp --active-set 0.05` 或 `0.001` 对照。

### 8.3 投影子问题构造

**投影问题**：记生效约束线性化为 $C\,\delta z + c = 0$， $H$ 为原始代价项的 Hessian（按平均对角元归一化，并加小的正则）。每一步求解

```math
\begin{aligned}
\min_{\delta x,\delta u}\quad & \frac{1}{2}\delta z^T H\,\delta z+\frac{1}{2\delta}\lVert C\,\delta z+c\rVert^2\\
\text{s.t.}\quad & \delta x_{t+1}=A_t\,\delta x_t+B_t\,\delta u_t,\qquad \delta x_0=0.
\end{aligned}
```

动力学是硬约束，生效约束以 $1/\delta$ 的二次罚并入。 $\delta$ 很小时接近精确投影；约束互相冲突时自动退化为阻尼最小二乘的折中。 $\delta$ 按 Levenberg–Marquardt 方式自适应：步长被接受后减小，被拒绝后增大。

### 8.4 Riccati Projection

**Riccati 递推**：上式是一个时变 LQR，每个时刻的二次项只涉及本时刻的 $\delta x_t,\delta u_t$，所以和 iLQR 的反向过程一样从末端递推：

$$
S_{uu}=Q_{uu}+B^TVB,\quad S_{ux}=Q_{ux}+B^TVA,\quad s_u=q_u+B^Tv,
$$

$$
K=-S_{uu}^{-1}S_{ux},\quad k=-S_{uu}^{-1}s_u,\quad V\leftarrow S_{xx}+S_{ux}^TK,\quad v\leftarrow s_x+S_{ux}^Tk.
$$

其中 $Q$、 $q$ 是“归一化的代价 Hessian + 生效约束的 $\nabla g\nabla g^T/\delta$”和对应的线性项。每步只需解一个 $N\times N$ 的小方程组，复杂度随时域长度线性增长，不需要组装全局矩阵。

**带反馈的前向积分**：解出 $k_t, K_t$ 后，从 $x_0$ 开始非线性地正向积分

$$
u'_t=u_t+\alpha k_t+K_t(x'_t-x_t),\qquad x'_{t+1}=f(x'_t,u'_t),
$$

$\alpha$ 从 1 开始折半，只有最大约束违反量下降时才接受。违反量相对下降小于 0.1% 时停止。

### 8.5 KKT Eigen

**稀疏 KKT** 沿用 Riccati 的二次项与线性项，并把固定的初始状态增量从决策变量中去掉。线性化动力学 $D \delta z=0$ 作为硬等式。两个后端求解同一个系统。

```math
\begin{bmatrix}
Q & D^T \\
D & 0
\end{bmatrix}
\begin{bmatrix}
\delta z \\
\lambda
\end{bmatrix}
=
\begin{bmatrix}
-q \\
0
\end{bmatrix}
```

[Eigen 后端](optimizer/altro/polished_altro/projection_solver.cc) 先检查动力学可行方向上的正曲率，再使用 `SparseLU`。固定初始状态后，等式约束将相邻阶段连接起来，KKT 系统同时求出整条轨迹的增量和动力学乘子。

### 8.6 KKT QDLDL

QDLDL 按原变量优先的顺序做 $LDL^T$ 分解。两个 KKT 后端都校验方程残差；方程求解成功只说明得到了线性化方向，仍需对候选轨迹进行非线性复核。

> 早期版本把动力学作为等式行和生效约束一起放进全轨迹 KKT 系统、用稀疏 $LDL^T$ 求解。所有行共用阻尼，约束冲突时会牺牲动力学（投影后残差最高 0.059），每次投影 3～12 ms。改用 Riccati 递推后为 0.04～0.5 ms，残差为 0，见第 10 章。

### 8.7 动力学一致性与约束复核

KKT 后端使用 $u'_t=u_t+\alpha\delta u_t$，Riccati 后端还使用状态反馈。两者都从初始状态重新积分，并要求最大约束违反量下降。每个方向最多试 6 个步长；阻尼初值为 $10^{-6}$，失败时乘 100，成功时缩小至原来的十分之一并受下限约束。

[ALTROSolver](optimizer/altro/polished_altro/altro_solver.hpp) 在开启参考重匹配时，投影结束后还会按新位置复核约束。若固定参考下已收敛、重匹配后又超限，可在剩余的 30 步总预算内继续校正。无改善时保留最后接受的轨迹并报告状态。

求解后，Step 4 用场景的道路边界和静态障碍物校验输出路径。校验沿相邻 `x/y` 点连成的折线扫掠半径 1 m 的圆，触碰边界或障碍物也判为失败。失败时输出首个冲突的路径段和对象，Step 5 仍导出绘图 CSV，程序返回非零。`--summary` 会同时显示校验通过的信息。

<a id="comparison"></a>

## 9. 与官方 HPIPM 的对照实验

### 9.1 实验设计与公平性

[对比入口](examples/solver_comparison.cpp) 让两种方法使用相同的车辆模型、初始控制、道路边界和权重模式。ALTRO 计入 AL-iLQR 和 Riccati 精修，另一侧计入本项目的 SQP 外循环、QP 构造、官方 HPIPM 求解和线搜索。两侧都排除独立复核和文件写入。详见 [SQP 与 HPIPM 的实现及计时口径](optimizer/sqp/README.md)。

**复现。** 本次在 Apple M1 Pro、macOS 27.2、GCC 14.1、Release（`-O3`）下运行。9 个场景各用固定和自适应两套权重，每组每个后端独立启动 20 次，轮换执行顺序。每组先取耗时 P50，再按组等权平均。第 10 章的 Linux 历史记录使用不同的机器和算例，不能与这批数据串联计算提速。

每条轨迹含 50 个状态、49 个控制，步长 0.2 s，时域 9.8 s。四种后端合计运行 1440 次，本章使用其中 720 次。下表每格按 **ALTRO / SQP + 官方 HPIPM** 排列。

### 9.2 九种测试场景

[场景定义](examples/scenarios/mp_scenarios.h) 给出初速及左侧、右侧、尾段的内缩量。内缩量描述道路几何，不等于车身净距。

| 场景 | 初速（m/s） | 左侧（m） | 右侧（m） | 尾段左侧（m） |
|---|---:|---:|---:|---:|
| default | 8.0 | 1.2 | 0.8 | 0 |
| open | 8.0 | 0.0 | 0.0 | 0 |
| left | 8.0 | 1.2 | 0.0 | 0 |
| right | 8.0 | 0.0 | 0.8 | 0 |
| alternating | 8.0 | 0.8 | 1.0 | 0 |
| slow | 5.0 | 1.0 | 0.8 | 0 |
| launch | 0.3 | 0.0 | 0.0 | 0 |
| threshold | 0.5 | 0.0 | 0.0 | 0 |
| tail | 8.0 | 1.2 | 0.8 | 0.85 |

### 9.3 求解效率

每组独立计算 P50 和 P95，单位为 ms。P95 由 20 次结果插值得到，适合发现异常较慢的组，不能当作实时性上限。

| 场景 | 自适应·P50 | 自适应·P95 | 固定·P50 | 固定·P95 |
|---|---:|---:|---:|---:|
| default | 6.25 / 7.35 | 6.50 / 7.62 | 6.20 / 7.16 | 6.45 / 7.57 |
| open | 5.68 / 6.52 | 5.83 / 6.73 | 3.51 / 6.35 | 3.63 / 6.52 |
| left | 5.95 / 9.20 | 6.18 / 10.04 | 6.36 / 12.00 | 6.55 / 12.36 |
| right | 3.88 / 6.21 | 4.00 / 6.43 | 4.75 / 5.98 | 5.08 / 6.30 |
| alternating | 3.85 / 4.80 | 3.98 / 5.09 | 3.39 / 5.64 | 3.50 / 5.88 |
| slow | 5.87 / 4.01 | 6.73 / 4.29 | 5.82 / 4.27 | 6.10 / 4.42 |
| launch | 2.07 / 4.45 | 2.15 / 4.64 | 2.15 / 4.22 | 2.31 / 4.39 |
| threshold | 3.45 / 5.69 | 3.56 / 5.91 | 3.49 / 5.68 | 3.65 / 5.85 |
| tail | 4.86 / 7.91 | 4.93 / 8.19 | 5.03 / 8.86 | 5.35 / 9.53 |

### 9.4 求解精度

下面按初始轨迹确定相同的代价缩放，在各自最终位置重匹配参考后复核。表中 $J$ 不含增广罚项，违反量取不等式残差正部的最大值，0 表示未检出正违反量。两种权重的目标函数不同，只比较同一组的两个解。

| 场景 | 自适应·J | 自适应·违反量 | 固定·J | 固定·违反量 |
|---|---:|---:|---:|---:|
| default | 77318.792 / 76071.084 | 2.5e-07 / 5.8e-10 | 77701.689 / 76501.860 | 2.1e-07 / 5.6e-10 |
| open | 84232.526 / 84205.442 | 7.4e-09 / 0 | 84750.306 / 84687.663 | 7.8e-07 / 0 |
| left | 76385.312 / 75608.777 | 2.6e-09 / 6.6e-11 | 77170.269 / 75899.403 | 2.8e-07 / 7.7e-09 |
| right | 83271.921 / 82289.152 | 8.4e-07 / 7.5e-09 | 83923.416 / 83045.993 | 9.1e-07 / 1.4e-08 |
| alternating | 53151.568 / 52644.584 | 2.9e-07 / 1.2e-07 | 54104.459 / 53086.688 | 1.1e-12 / 3.7e-09 |
| slow | 81088.359 / 81080.921 | 6e-07 / 0 | 82323.095 / 82291.563 | 9.9e-08 / 0 |
| launch | 11145.456 / 11145.439 | 5.4e-08 / 0 | 12303.921 / 12303.913 | 5.3e-08 / 0 |
| threshold | 15822.389 / 15822.352 | 1e-07 / 0 | 15822.803 / 15822.822 | 1e-07 / 0 |
| tail | 71894.661 / 69791.849 | 5.7e-13 / 1.7e-09 | 72154.500 / 69994.807 | 1.7e-13 / 3e-10 |

### 9.5 轨迹质量

以下均为自适应权重。差值按同一时刻配对，分别取全程绝对峰值；各列峰值可能发生在不同时间。横向 jerk 按第 6 章公式计算。

| 场景 | 位置差（m） | 横向差（cm） | 速度差（m/s） | 横向jerk峰值（m/s³） |
|---|---:|---:|---:|---:|
| default | 0.8575 | 4.34 | 0.3570 | 1.927 / 1.831 |
| open | 0.1595 | 1.26 | 0.0428 | 2.405 / 2.396 |
| left | 0.9211 | 3.23 | 0.3167 | 1.565 / 1.457 |
| right | 0.8071 | 8.29 | 0.2569 | 3.208 / 2.701 |
| alternating | 0.1837 | 8.26 | 0.1378 | 3.923 / 3.378 |
| slow | 0.0531 | 0.98 | 0.0190 | 2.272 / 2.241 |
| launch | 0.0004 | 0.01 | 0.0002 | 2.019 / 2.019 |
| threshold | 0.0035 | 0.06 | 0.0014 | 2.080 / 2.080 |
| tail | 1.5823 | 12.29 | 0.5988 | 2.170 / 1.720 |

### 9.6 对比结论

**如果应用能接受本次测试中的轨迹差异和代价差距，ALTRO 的速度优势明显。** 18 组实验中，ALTRO 有 16 组更快，仅在两套权重的 `slow` 场景中较慢。各组求解耗时中位数的平均值为 4.59 ms，比 SQP + 官方 HPIPM 的 6.46 ms 低 29.0%。两种方法的全部 720 条轨迹均通过车身扫掠几何检查。

**SQP + 官方 HPIPM 在 18 组中有 17 组取得更低的最终代价，相对 ALTRO 平均降低 0.94%。** 它在抑制横向加速度的急剧变化上也更有优势。按第 9.5 节的显示精度，自适应权重下 9 个场景中有 7 个横向 jerk 峰值更低，另 2 个持平。峰值反映变化最剧烈的时刻，无法单独衡量整段轨迹的平滑性。

- `launch` 与 `threshold` 的最大位置差都小于 4 mm。这里即使代价可排出先后，轨迹也几乎重合。
- `tail` 两套权重下 SQP 的代价均低约 3%。结合[轨迹图](#results)可看到，主要差异来自纵向行驶进度。仅凭最终值无法把差距归因于某个求解步骤。
- 固定权重 `left` 的 SQP 结果满足可行性阈值，但线搜索停滞。汇总保留该组并单独报告状态，避免只统计正常收敛的样本。

<a id="history"></a>

## 10. 历史优化记录

最新实测耗时见[第 10.8 节](#altro-timing-20261216)。第 10.1～10.7 节保留原实验的版本称呼、数据和图表。“当前版本”指各次记录时的实现。

### 10.1 PR #8～#17 优化记录

下表对比的是 PR #8 ～ #17 合并前后的 `ALTRO` 分支（合并前为提交 `fb0e35e`）。两个示例都走完整流程：先 AL-iLQR，再 polishing。耗时取 5 次运行的中位数（Linux，`-O2`）。

| 指标 | 曲率平滑：优化前 | 曲率平滑：优化后 | 横纵向耦合：优化前 | 横纵向耦合：优化后 |
| --- | --- | --- | --- | --- |
| AL-iLQR 结束状态 | Problem Solved | Problem Solved | 罚因子到上限 | **Problem Solved** |
| AL-iLQR 迭代次数 | 35 | 10 | 113 | 77 |
| AL-iLQR 耗时 | 2.33 ms | 0.80 ms | 23.5 ms | 18.0 ms |
| AL-iLQR 后最大约束违反 | 0.0064 | 0.0044 | 0.45 | 0.0057 |
| AL-iLQR 结果车身越出道路边界 | 无 | 无 | **0.61 m** | 无（最小净距 0.10 m） |
| 投影（polishing）耗时 | 3.37 ms | 0.04 ms | 11.8 ms | 0.47 ms |
| 投影步数 | 10 | 1 | 16 | 6 |
| 投影后最大约束违反 | 0.0047 | **2.9e-7** | 0.049 | **3.0e-7** |
| 投影后动力学残差 | 0.002 | **0** | 0.059 | **0** |
| 总耗时 | 5.74 ms | **0.89 ms** | 35.5 ms | **18.6 ms** |

说明：

- “约束违反”是求解器内部的值（不同约束单位不同，部分乘了权重）；“车身越出道路边界”是用车身边缘到边界折线的距离独立计算的，单位是米。
- 优化前，横纵向耦合示例 polishing 后违反量看起来降到了 0.049，但那是靠破坏动力学换来的（残差 0.059），轨迹实际开不出来。
- 横纵向耦合示例的测试场景做了调整：原场景第一段窄路离起点只有约 8 m、初速 10 m/s，几何上几乎不可行；现在窄路后移到约 20 m 外，初速 8 m/s，障碍物收窄量不变。

![polishing 收敛对比](docs/images/projection_convergence.png)

polishing 改成 Riccati 递推后，动力学严格满足、收敛快：曲率平滑示例 1 步、横纵向耦合示例 6 步就降到 1e-7 量级。优化前的稀疏 KKT 版本停在 1e-3 ～ 1e-2，同时留下动力学残差。

第 3.1 节的轨迹图与上面的精修图来自这批优化。

主要改动（每项对应一个 PR）：

| PR | 改动 |
| --- | --- |
| #8 | 逐轮日志默认关闭，汇总在停表后打印，并按约束统计违反量 |
| #9 | 航向约束支持上下界不对称，限制参考加速度 |
| #10 | 用跟踪控制律生成初始解，替代全 0 控制量 |
| #11 | 修复参考轨迹生成中的整数除法 |
| #12 | 参考点、航向和边界按车的实际位置更新（原 `UpdateConfig` 从未生效） |
| #13 | 两层安全余量（最小距离硬约束 + 舒适距离软约束）、窄处降速、调整测试场景 |
| #14 | polishing 改用 Riccati 递推，按反馈增益正向积分 |
| #15 | 曲率平滑示例改用两层安全余量 |
| #16 | 限速约束投影提速（热启动的局部牛顿投影） |
| #17 | 两个示例改用 `ALTROSolver`，自动执行 polishing |

#### 后续的耗时优化

在上表“优化后”的基础上，又做了两轮只针对耗时的改动，不改变算法。以下统一以 PR #8 ～ #17 合并前的 35.5 ms 为基准。两轮优化的数据另取 31～41 次运行的中位数（Linux，`-O2`），跨批次降幅供参考。

| 版本 | 横纵向耦合：总耗时 | 相对 35.5 ms 的降幅 |
| --- | ---: | ---: |
| PR #8 ～ #17 合并前 | 35.5 ms | 0% |
| 上表“优化后” | 18.6 ms | 约 47.6% |
| 去掉热路径上的堆分配 | 17.0 ms | 约 52.1% |
| 位置积分对称配对 + 限速投影直接用单位切线 | 12.4 ms | 约 65.1% |
| 当前版本（Riccati） | **10.912 ms** | **约 69.3%** |

末行来自独立测量（Linux x86_64、GCC 11.4、CMake Release，固定在 CPU 15，每组取 151 次运行的中位数）。分阶段耗时和其他后端的结果见 [Polishing benchmark](#polishing-benchmark)。

### 10.2 堆内存分配优化

- **堆分配**：位置积分原来每次调用都在堆上建两个 `std::vector`，改为栈上定长数组；梯度范数、配置更新里的重复分配也一并去掉。求解结果逐字节不变。

### 10.3 Gauss–Legendre 积分优化

- **对称配对**：10 个 Gauss–Legendre 节点关于区间中点对称，在中点航向的坐标系里奇数项相互抵消，每步的三角函数求值从 20 次降到 12 次。与逐点求和只差舍入误差：轨迹位置最大变化 6e-11 m，迭代次数和约束违反量不变。

### 10.4 Frenet 投影优化

- **单位切线**：限速约束把车的位置投影到参考线时，原来先用 `atan2` 求航向再算 `sin`、`cos`，现在直接把样条导数归一化。

<a id="polishing-benchmark"></a>

### 10.5 Polishing 求解器性能对比

下表为早期的 macOS arm64 实测，使用 Apple Clang 14.0.3 和 CMake Release 构建。每个示例的每种方法预热 1 次，再交错运行 31 次取中位数。耗时覆盖整个 polishing，包括矩阵装配、求解和前向积分。AL-iLQR 和 CSV 导出在投影计时之外。

| 示例 | 求解方法 | Polishing 耗时（ms） | 接受步数 | 投影前最大违反量 | 投影后最大违反量 | 动力学残差 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 曲率平滑 | Riccati（默认） | **0.038** | 1 | `4.35085e-3` | `2.91901e-7` | 0 |
| 曲率平滑 | KKT · Eigen SparseLU | 0.690 | 1 | `4.35085e-3` | `2.91906e-7` | 0 |
| 曲率平滑 | KKT · QDLDL | 0.113 | 1 | `4.35085e-3` | `2.91829e-7` | 0 |
| 横纵向耦合 | Riccati（默认） | **1.617** | 19 | `8.58394e-3` | `3.92235e-7` | 0 |
| 横纵向耦合 | KKT · Eigen SparseLU | 11.791 | 18 | `8.58394e-3` | `5.716e-7` | 0 |
| 横纵向耦合 | KKT · QDLDL | 2.476 | 15 | `8.58394e-3` | `9.72913e-7` | 0 |

当前版本在 Linux x86_64、GCC 11.4、CMake Release 下固定在 CPU 15 测量，每组取 151 次运行的中位数。

| 示例 | 求解方法 | AL-iLQR（ms） | 投影（ms） | `Solve()` 总耗时（ms） |
| --- | --- | ---: | ---: | ---: |
| 曲率平滑 | Riccati（默认） | 0.541 | 0.040 | **0.608** |
| 曲率平滑 | KKT · Eigen SparseLU | 0.541 | 0.671 | 1.240 |
| 曲率平滑 | KKT · QDLDL | 0.541 | 0.124 | 0.690 |
| 横纵向耦合 | Riccati（默认） | 10.530 | 0.325 | **10.912** |
| 横纵向耦合 | KKT · Eigen SparseLU | 10.536 | 4.340 | 14.940 |
| 横纵向耦合 | KKT · QDLDL | 10.534 | 1.541 | 12.146 |

脚本核对各后端实际执行了投影，以及 AL-iLQR 的迭代数和投影前违反量一致。

```bash
python3 benchmark/projection/run.py "$bin" --runs 31
```

### 10.6 Eigen 与 QDLDL 对比

`benchmark/ldl_eigen_vs_qdldl/` 对比 Eigen `SimplicialLDLT` 和 QDLDL 在 KKT 系统上的符号分析、数值分解和求解耗时。矩阵按早期 polishing（改用 Riccati 递推之前）的结构随机生成：代价 Hessian、动力学行和生效约束行。两个库的源码在 `third_party/` 中，不需要另外安装，也不需要 CMake：

```bash
benchmark/ldl_eigen_vs_qdldl/run.sh
```

一次实测（Linux，g++ `-O3`，两者都用 AMD 排序，耗时为中位数，单位微秒）：

| 规模 | 库 | 符号分析 | 数值分解 | 求解 |
| --- | --- | --- | --- | --- |
| 曲率平滑（790 阶） | Eigen | 102 | 39 | 10 |
| | QDLDL | 9 | 27 | 8 |
| 横纵向耦合（862 阶） | Eigen | 230 | 56 | 13 |
| | QDLDL | 12 | 38 | 11 |
| 时域 200 步（3412 阶） | Eigen | 1010 | 222 | 53 |
| | QDLDL | 47 | 156 | 43 |

- 排序相同时两者填充量相同，QDLDL 的数值分解快约 30%、求解快约 20%；
- “符号分析”一列不能直接比较：Eigen 的时间包含计算 AMD 排序，QDLDL 不带排序算法，这里借用了 Eigen 算出的排序；
- 不做排序时两者的分解都要慢 30%～50%，排序比选哪个库影响更大；
- 随机矩阵沿用早期对所有约束行加阻尼的结构。当前真实轨迹的求解耗时见第 10.5 节的 polishing benchmark。

### 10.7 历次性能优化总结

第 10.2～10.4 节记录的两轮优化针对横纵向耦合示例。当前版本的曲率平滑示例使用默认 Riccati 后端，`Solve()` 耗时中位数为 **0.608 ms**。测量条件见 [Polishing benchmark](#polishing-benchmark)。

关于这两轮改动叠加后的效果：

- 第一轮的耗时下降主要来自去掉旧位置积分里的堆分配。第二轮把前向积分整体换成了配对公式，那段代码已不在热路径上，所以两轮的提速不能简单相加。
- 第一轮里其余的小改动（梯度范数、配置更新、`reserve`）在第二轮的基线上效果已经小于测量波动：把“只有第二轮”和“两轮都有”绑在同一个核上交替各跑 61 次，用 GCC 12.3 测得后者快 2.0～2.3%（12.55 → 12.27 ms），而用 GCC 11.4 的另一组测量得到的是慢约 2.9%。两个版本的输出逐字节一致。
- 结论是这类 ±3% 以内的差别取决于编译器和代码布局，不能当作改动本身的效果；只有十个百分点以上的变化才值得写进上表。第一轮的改动仍然保留，因为其中包含两处越界读的修复。

**横纵向耦合的总耗时约下降 69.3%**，从 PR #8 ～ #17 合并前的 35.5 ms 降至当前版本的 10.912 ms。两组数据来自不同测量批次，这一比例仅供参考。

<a id="altro-timing-20261216"></a>

### 10.8 最新性能与优化成果

经过多轮算法与工程优化，ALTRO 在横纵向耦合轨迹规划示例中的求解总耗时从早期记录的 **35.5 ms** 降至最新实测的 **6.174 ms**。

| 优化阶段 | 横纵向耦合求解总耗时 |
|---|---:|
| PR #8～#17 合并前 | 35.5 ms |
| PR #8～#17 合并后 | 18.6 ms |
| 去掉热路径上的堆分配 | 17.0 ms |
| 优化位置积分与限速投影 | 12.4 ms |
| 采用 Riccati 精修 | 10.912 ms |
| **最新版本（2026-12-16）** | **6.174 ms** |

最新版本在 Apple M1 Pro 上使用 GCC 14 Release 构建。横纵向耦合示例采用 `default` 场景和自适应权重，曲率平滑示例同期实测为 **0.549 ms**。两个示例各预热 1 次，再交替运行各 31 次，取包含 AL-iLQR 和 Riccati 精修的求解总耗时中位数。此前各阶段的测试条件见本章对应小节。

**在第 9 章的同条件对照实验中，ALTRO 的求解速度已超过基于开源 HPIPM 的 SQP 方案。** 在 9 个场景、两套权重组成的 18 组测试中，ALTRO 有 16 组更快。各组求解耗时中位数的平均值为 **4.59 ms**，相比 SQP + HPIPM 的 **6.46 ms** 降低了 **29.0%**。

两种方案的全部 720 条轨迹均通过车身扫掠几何检查。SQP + HPIPM 的最终目标函数值平均低 0.94%，在自适应权重下有 7 个场景的横向 jerk 峰值更低，其余 2 个按表中精度持平。

<a id="config"></a>

## 11. 配置参数说明

以下示例沿用[快速开始](#quickstart)中的 `$bin`。

### 11.1 代价、约束与默认配置

两个示例分别使用 [alilqr.conf](config/alilqr.conf) 和 [mp.conf](config/mp.conf)。CMake 将默认配置复制到构建目录的 `bin/`。从其他工作目录运行时，程序也使用这份默认配置。

调用方用各自的 `BuildScene()` 提供场景和参考数据，再调用 [BuildALTROSolver()](optimizer/altro/build_altro_solver.hpp) 登记代价和约束、加载配置、组装 OCP、初始化 `x0/u0`，并返回配置好的求解器。调用方再调用 `Solve()`，根据求解状态处理结果和导出 CSV。

复制对应的默认配置，调整代价权重、求解上下限、各约束的初始 `dual` 和 `penalty`，或修改 `projection_method`。显式传入的第二个位置参数优先于文件中的投影后端。

```bash
mkdir -p out
cp config/mp.conf out/mp-custom.conf
"$bin/mp" out --config out/mp-custom.conf --summary
```

配置格式为 `key=value`，支持空行和 `#` 注释。缺项、未知项、重复键或非法值会在组装 OCP 前报错退出。场景中的道路边界、参考轨迹和沿弧长的限速仍由各示例的 `BuildScene()` 生成。

`costs` 和 `constraints` 是必填的逗号分隔列表。组装器按列表顺序加载当前模型支持的代价和约束。每个启用的约束都需要对应的 `constraint.<name>.dual` 和 `constraint.<name>.penalty`。停用约束时，同时移除它的两个参数。已有自定义配置可从对应的默认配置复制这两行，保留原有注册顺序和参数。

### 11.2 切换精修后端

**默认使用 Riccati 递推。** `alilqr` 和 `mp` 的第一个参数是 CSV 输出目录，第二个参数可选，用来切换 polishing 的求解方法。

```bash
mkdir -p out
"$bin/mp" out            # 默认 Riccati，也可显式传 riccati
"$bin/mp" out kkt-eigen  # KKT，使用 Eigen SparseLU
"$bin/mp" out kkt-qdldl
"$bin/mp" out riccati --summary
```

C++ 调用方可在 `Solve(...)` 前调用 `set_projection_method(...)`，传入 `altro::ProjectionMethod::KKTEigen` 或 `altro::ProjectionMethod::KKTQdldl`。显式选择 Riccati 时传 `altro::ProjectionMethod::Riccati`。

`Solve(...)` 返回 `altro::ProjectionStatus`，状态和控制输出保留最后接受的轨迹。两个示例默认关闭求解汇总，可在命令末尾加 `--summary` 查看投影状态、耗时、约束违反量和动力学残差。投影启动后如果未达到容差，示例仍会向标准错误打印提示、导出近似轨迹和道路 CSV，并返回非零退出码。

## 12. 如何扩展

新增模型、代价或约束时，建议沿用现有接口，不要直接修改求解器主循环：

1. 继承 `ModelBase<T, M, N>`，实现 `ForwardCalculation`、`JacobianX`、`JacobianU`。手写的 Jacobian、梯度与 Hessian 可在光滑区间用中心差分逐项核对，按各自的计算契约和数值尺度设置绝对及相对容差。近似导数应注明适用范围，分段交界处分别检查两侧；
2. 继承 `CostFunc<T, M, N>`，实现 `Evaluate`、`Gradient`、`Hessian`，并从 `CostTermConfig` 读取参数；
3. 继承 `Constraint<T, M, N, Equality>` 或 `Constraint<T, M, N, Inequality>`，实现约束值、梯度和 Hessian 接口；
4. 在入口文件创建 `OCPInterface`，依次设置 `CostTermConfig`、`CostUnion`、代价项、约束项和模型；
5. 以正确长度初始化 `Controls`，再调用 `ALTROSolver::Solve`（先 AL-iLQR，再按需 polishing；只要 AL-iLQR 时可直接用 `ALILQRSolver::Solve`）。C++ 求解器默认打印求解汇总，可用 `set_print_summary(false)` 关闭。用 `set_verbose(true)` 打开逐轮日志。
6. 需要查看结果时，用 `common/csv_writer.hpp` 中的 `WriteCsv` 导出，再用脚本画图。

仓库目前显式实例化了 `double` 下的部分维度组合（包括 `5×1`、`4×2`、`6×2`）。如需引入新的状态/控制维度，应同时检查各模板实现文件中是否需要补充显式实例化。

若使用现有横纵向示例，还需在[车辆注册表](motion_planning/term_registry.hpp)中登记新项，并同步修改 `mp.conf`。若希望精修能区分多个约束边界，还应提供原始子约束及其梯度。改动后先用 [test_derivatives](tests/motion_planning/test_derivatives.cpp) 校验导数，再跑全部场景检查可行性。

### 代码格式

C++ 代码风格由根目录的 `.clang-format` 定义（4 空格缩进、行宽 120、不重排 `#include`、不改写注释），用 `scripts/format.sh` 调用 clang-format：

```bash
scripts/format.sh                    # 格式化当前工程的 C++ 源文件
scripts/format.sh --changed          # 只格式化相对 origin/main 有改动的文件
scripts/format.sh --check            # 只检查不修改，有未格式化的文件时返回 1
```

clang-format 不在 `PATH` 中时，用 `CLANG_FORMAT=/path/to/clang-format` 指定。`alilqr/` 是旧快照，不参与格式化。

## 13. 测试与已知边界

`ctest --preset "$preset"` 覆盖模型导数、约束、精修后端、场景回归、几何复核和 SQP 对照。以下命令可单独检查与 ALTRO 相关的测试：

```bash
ctest --preset "$preset" -R 'projection|derivatives|mp-adaptive|path-validation'
```

- 道路与障碍物来自[内置场景](examples/scenarios/mp_scenarios.h)，覆盖范围有限，无法代表所有道路条件；
- `test` 保留手工实验输出，也由 CTest 运行其中的约束回归；
- 求解器仍是局部优化方法，初值、权重、罚因子、离散步长和参考线光滑度都会显著影响收敛质量；
- 增广拉格朗日的二阶项使用 Gauss–Newton 近似，忽略约束的二阶导数；
- polishing 只适合在 AL-iLQR 已接近可行时做最后修正（默认违反量 < 0.1 才执行）；约束互相冲突时它给出的是最小二乘折中，而不是可行解；
- 约束是否可行比求解器参数更关键：测试场景本身不可行时（例如通道宽度正好等于车宽加余量），调罚因子无济于事；
- 仓库中未包含 `LICENSE` 文件。复用、发布或商用前应先由维护者明确许可条款。

## 14. 参考文献与延伸阅读

1. Brian E. Jackson. [*AL-iLQR Tutorial*](https://bjack205.github.io/papers/AL_iLQR_Tutorial.pdf), 2019. 本仓库增广拉格朗日 iLQR 推导与实现的主要参考。
2. Brian E. Jackson and Taylor A. Howell. [*iLQR Tutorial*](https://rexlab.ri.cmu.edu/papers/iLQR_Tutorial.pdf), 2019. LQR/iLQR 的基础推导与实现背景。
3. Taylor A. Howell, Brian E. Jackson, and Zachary Manchester. [*ALTRO: A Fast Solver for Constrained Trajectory Optimization*](https://publications.ri.cmu.edu/altro-a-fast-solver-for-constrained-trajectory-optimization), IROS 2019, pp. 7674–7679. AL-iLQR 与 solution polishing 的原始 ALTRO 论文。
4. Brian E. Jackson, Tarun Punnoose, Daniel Neamati, Kevin Tracy, Rianna Jitosho, and Zachary Manchester. [*ALTRO-C: A Fast Solver for Conic Model-Predictive Control*](https://publications.ri.cmu.edu/altro-c-a-fast-solver-for-conic-model-predictive-control), ICRA 2021. 关于 ALTRO 思路在凸锥 MPC 中的扩展。
5. Yuval Tassa, Tom Erez, and Emanuel Todorov. [*Synthesis and Stabilization of Complex Behaviors through Online Trajectory Optimization*](https://doi.org/10.1109/IROS.2012.6386025), IROS 2012. iLQR/DDP 在线轨迹优化的重要参考。
6. Yajia Zhang, Hongyi Sun, Ruizhi Chai, Daike Kang, Shan Li, and Liyun Li. [*Optimal Vehicle Trajectory Planning for Static Obstacle Avoidance using Nonlinear Optimization*](https://arxiv.org/abs/2307.09466), arXiv:2307.09466, 2023. 与 `motion_planning/` 中车辆状态、舒适性和道路约束建模相关的背景材料。
7. LTsommer. [*一种 AL-iLQR 的框架实现和应用*](https://zhuanlan.zhihu.com/p/703259867), 2024. 本项目的原始开发记录与实验说明。
