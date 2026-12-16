# SQP + 官方 HPIPM 与自研原始对偶内点法

## 1. 项目说明

[根目录的 ALTRO 实验](../../README.md)比较两条完整求解流程。这里的 SQP 外循环由本项目实现，官方 HPIPM 0.1.4 负责求解每轮的增量最优控制二次规划（OCP-QP）。切换到 `native` 后，同一外循环使用自研内点法。

这里关注两个问题：在相同的车辆模型和道路约束下，SQP 如何得到一条动力学一致的轨迹？固定 SQP 外循环，只更换 QP 后端，会怎样影响求解耗时与最终代价？[第 9 节](#9-官方-hpipm-与自研-ipm-对比)给出实测结果。

## 2. 快速开始

在仓库根目录构建，使用支持浮点 `std::from_chars` 的 C++17 编译器。下例适用于本机 Apple Silicon 和 Homebrew GCC 14。初次配置在构建目录下载并校验 BLASFEO 和 HPIPM 0.1.4。离线时用 CMake 的 `FETCHCONTENT_SOURCE_DIR_BLASFEO` 与 `FETCHCONTENT_SOURCE_DIR_HPIPM` 指向对应的解压目录。

```sh
CXX=g++-14 cmake --preset default
cmake --build --preset default
ctest --preset default
build/default/bin/sqp_mp official default adaptive build/run-official
build/default/bin/sqp_mp native default adaptive build/run-native
python3 benchmark/altro_vs_hpipm/run_benchmark.py build/default/bin/sqp_mp build/bench --repeats 20
python3 -B benchmark/altro_vs_hpipm/plot_results.py build/bench --weights adaptive --scene-dir build/default/tests/scenarios/default
```

绘图需要 matplotlib。若两次实验使用相同物理场景，执行
`python3 -B benchmark/altro_vs_hpipm/compare_clearance.py BEFORE AFTER --scenes build/default/tests/scenarios`。
脚本对每个障碍物分别寻找车身扫掠的最近位置，并在该位置同时计算对侧物理边缘净距。

使用根目录的 `./build.sh` 时，若本机定义了 `release` 预设，请将上面的 `build/default` 换为 `build/release`，运行 `ctest --preset release` 生成绘图用场景数据。单次求解后先看输出目录里的 `metrics.csv`，再看 `trajectory.csv`。

### 场景与权重

- 选择 `al`、`altro`、`official` 或 `native`。四者共享 mp.conf、初始控制和真实几何。用 `fixed` 或 `adaptive` 选择权重。耗时覆盖求解过程，独立复核和写文件在计时之外。
- 在 `examples/scenarios/mp_scenarios.h` 中用 `{内缩米数, ObstacleType}` 描述左、右及尾部静态物体。未标注类型的非零内缩按 Unknown 处理。例子为 `MpScenario{"example", 8.0, {1.2, ObstacleType::ParkedVehicle}, {0.8, ObstacleType::FixedObject}, {}, 0.0, 0.45}`。末两项为左右白实线距离物理边缘的内缩量。零表示该侧未提供标线。
- 全部静态物体的车身净距最低为 0.15 m。根据同一站点两侧剩余空间再给每个受影响侧分配最多 0.05 m 的离散采样余量。沿参考线前后 2 m 逐渐收放规划边界，原几何不变。白实线只影响软偏好，物理路沿仍约束车身。偏好距离见 `ObstacleComfort`，是场景实验参数。
- 查看 `metrics.csv` 中的 status、violation、dynamics 和 geometry。feasible_stalled 表示线搜索停滞但满足可行性阈值。geometry 对相邻车心连线做圆形扫掠，未通过则命令返回 2，输出仅供诊断。geometry 与求解器收敛分开统计。

## 3. SQP 数学原理

记车辆状态、控制序列为 $X,U$，原始软代价之和为 $J$，不等式按可行时非正的约定书写：

$$
\begin{aligned}
\min_{X,U}\quad &J(X,U)=\sum_{k=0}^{N-1}\ell_k(x_k,u_k)+\ell_N(x_N)\\
\text{s.t.}\quad & x_0=x_{\rm init},\qquad x_{k+1}=f_k(x_k,u_k),\\
&g_k(x_k,u_k)\le 0,\qquad g_N(x_N)\le 0.
\end{aligned}
$$

序列二次规划（SQP）在当前轨迹附近建立一个二次规划（QP）。代价用二次模型近似，动力学和约束用一阶模型近似。QP 求出的方向只描述局部变化。外循环把控制增量应用到非线性车辆模型，再根据真实代价和约束决定接受多少。这个过程将**原问题的收敛判据**与**每轮 QP 的数值精度**分开。

[GenerateTrajectory](sqp_solver.cpp) 从当前已接受的轨迹出发。每轮先匹配道路参考和边界，刷新代价项，再构建 QP。初始代价缩放只在第 0 轮执行。一次求解最多构建 60 个 QP。

## 4. OCP-QP 子问题构造

记标称状态和控制为 $\bar x_k,\bar u_k$，阶段变量为 $d_k=[\delta x_k;\delta u_k]$。车辆有 6 维状态和 2 维控制，终端只保留状态增量。[QP 构造器](ocp_qp_builder.cpp) 使用下列形式：

$$
\begin{aligned}
\min_d\quad &\sum_{k=0}^{N}\left(q_k^T d_k+\tfrac12 d_k^T H_k d_k\right)\\
\text{s.t.}\quad &\delta x_0=0,\\
&\delta x_{k+1}=A_k\delta x_k+B_k\delta u_k,\quad k<N,\\
&G_k d_k\leq -g_k(\bar x_k,\bar u_k).
\end{aligned}
$$

- **动力学**。标称状态由非线性模型前向积分生成，线性化动力学的常数残差为零。$A_k,B_k$ 由模型的 Jacobian 给出。
- **代价**。累加软代价的一阶和二阶项。向心加速度和向心 jerk 的单项代价 $l>10^{-16}$ 时，采用 $\nabla l\nabla l^T/(2l)$ 的 Gauss–Newton 近似，其余情形调用该项的 Hessian。梯度和 Hessian 同乘 $10^{-3}$，随后对角线加 $10^{-6}$。若 Cholesky 分解失败，再将特征值下限设为 $10^{-6}$。
- **约束**。将 $g_k\leq 0$ 线性化为增量上界。位置相关限速在本轮 QP 中按标称位置固定，试探轨迹仍按候选位置重新检查限速。

例如某一时刻的速度上限为 8 m/s，标称速度为 8.3 m/s。固定该点的限速后，QP 需要满足 $\delta v_k\le -0.3$。若采用半步更新，非线性轨迹上的违反量未必消失，线搜索要重新评估全程。

## 5. 官方 HPIPM 接入

[约束适配层](../qp/hpipm_solver/hpipm_constraint.cpp) 先消去固定的初始状态增量。只含一个非零系数且系数为 $+1$ 或 $-1$ 的行可转换为变量上下界，同一变量的多条边界取交集。其余耦合约束保留为一般线性约束。适配层将项目的状态在前顺序映射为 HPIPM 的控制在前顺序。

项目按 `[dx, du]` 存放阶段向量，HPIPM 的边界变量索引按 `[du, dx]` 排列。以六维状态、二维控制的普通节点为例，项目中下标为 0 的状态对应 HPIPM 下标 2，下标为 6 的控制对应下标 0。代价分块传入 $Q=H_{xx}$、$R=H_{uu}$、$S=H_{ux}$。初始节点消去固定的状态，终端没有控制。求解成功后，[ReadSolution](../qp/hpipm_solver/hpipm_solver.cpp) 按项目顺序还原增量，并将初始状态增量填为零。

[HPIPM 适配器](../qp/hpipm_solver/hpipm_solver.cpp) 使用双精度和 `BALANCE` 配置，单次 QP 最多迭代 80 次，驻点、等式、不等式和互补残差容差均设为 $10^{-7}$。

## 6. 自研 Primal-Dual IPM

以下推导对应 [PrimalDualIPMSolver::Solve](../qp/primal_dual_ipm/primal_dual_ipm_solver.cpp)。用 $z_k$ 表示第 4 节的 QP 变量 $d_k$，用 $\Delta z_k$ 表示内点法本轮的 Newton 方向。只有求完 QP 后，外层 SQP 才使用 $z_k$ 尝试更新车辆轨迹。

### 6.1 松弛变量和对偶变量

[InitializeStage](../qp/primal_dual_ipm/primal_dual_ipm_solver.cpp) 将有限上界 $Gz\le u$ 和有限下界 $Gz\ge l$ 分别写成 $Gz\le u$ 和 $-Gz\le-l$，略去无限侧，汇总为 $Cz\le h$。引入松弛量 $s$、不等式乘子 $y$ 和动力学乘子 $\pi$：

$$
Cz+s=h,\quad s\ge0,\quad y\ge0.
$$

每个 QP 从 $z=0,\ \pi=0,\ s_i=\max(h_i,1),\ y_i=1/s_i$ 开始。此时松弛量与乘子严格为正，但原始约束可能不满足，所以迭代需要同时消除可行性残差和互补残差。

### 6.2 KKT 条件

令 $E$ 选出阶段向量的状态部分，$F_k=[A_k\ B_k]$。动力学写为 $F_kz_k+b_k-Ez_{k+1}=0$，其中本项目的车辆 QP 取 $b_k=0$。按 [EvaluateKKTResiduals](../qp/primal_dual_ipm/primal_dual_ipm_solver.cpp) 的符号，最优解应满足：

$$
\begin{aligned}
r_{d,k}&=H_kz_k+q_k+C_k^Ty_k-E^T\pi_k+F_k^T\pi_{k+1}=0,\\
r_{e,k}&=F_kz_k+b_k-Ez_{k+1}=0,\\
r_{i,k}&=C_kz_k+s_k-h_k=0,\\
r_{c,k}&=s_k\odot y_k=0.
\end{aligned}
$$

终端省略下一阶段项与动力学行。初始状态增量始终固定为零。对全部 $m$ 个单边不等式，平均互补量为 $\mu=s^Ty/m$；无不等式时取零。

### 6.3 Newton 方程与消元

省略阶段下标，记 $S=\operatorname{diag}(s)$、$Y=\operatorname{diag}(y)$。将松弛等式和互补条件线性化：

$$
C\Delta z+\Delta s=-r_i,\qquad
Y\Delta s+S\Delta y=-\widehat r_c.
$$

先消去 $\Delta s$，得

$$
\Delta y=\eta+S^{-1}YC\Delta z,\qquad
\eta=S^{-1}(Yr_i-\widehat r_c).
$$

把它代回驻点方程，阶段 Hessian 变成 $M=H+C^TS^{-1}YC$，线性项变成 $r_d+C^T\eta$。动力学方向满足 $E\Delta z_{k+1}=F_k\Delta z_k+r_{e,k}$。这样只需对状态和控制求解带动力学等式的二次问题，随后回代恢复 $\Delta s,\Delta y$。

### 6.4 Predictor-Corrector

1. **预测**。取 $\widehat r_c=s\odot y$，求仿射方向。按第 6.6 节的规则分别把原始、对偶步长推到边界，计算试探后的平均互补量 $\mu_{\rm aff}$。
2. **选择中心目标**。当 $\mu>0$ 时，令 $\sigma=\operatorname{clamp}(\mu_{\rm aff}/\mu,0,1)^3$，目标取 $\tau=\max(0.01\mu,\sigma\mu)$。当 $\mu=0$ 时目标为零。
3. **校正**。令 $\widehat r_c=s\odot y+\Delta s_{\rm aff}\odot\Delta y_{\rm aff}-\tau\mathbf1$，重算含二阶乘积修正的完整方向。实际更新只使用校正后的方向。

预测和校正之间没有修改 $s,y$，所以 $M$ 相同。每轮只需做一次矩阵分解，两次递推使用不同的右端项。

### 6.5 Riccati 递推

[RiccatiSolver](../qp/primal_dual_ipm/riccati_solver.cpp) 按时间从后向前消去控制变量。终端取 $P_N=M_N$，普通节点按状态、控制分块：

$$
\begin{aligned}
Q_k&=M_k+F_k^TP_{k+1}F_k,\\
K_k&=-Q_{uu}^{-1}Q_{ux},\\
P_k&=Q_{xx}+Q_{xu}K_k.
\end{aligned}
$$

代码对 $Q_{uu}$ 做 LLT 分解，通过解线性方程得到增益。令 $a_k=r_{d,k}+C_k^T\eta_k$，终端 $p_N=a_N$。每次给定右端项，反向计算

$$
w_k=a_k+F_k^T(p_{k+1}+P_{k+1}r_{e,k}),\qquad
k_{\rm ff}=-Q_{uu}^{-1}w_u,\qquad
p_k=w_x+K_k^Tw_u.
$$

前向从 $\Delta x_0=0$ 出发，按 $\Delta u_k=k_{\rm ff}+K_k\Delta x_k$ 和第 6.3 节的动力学方向递推，同时恢复 $\Delta\pi_k=P_k\Delta x_k+p_k$。这里的 $\Delta x,\Delta u$ 是 $\Delta z$ 的两个分块。

### 6.6 步长选择与收敛条件

对正变量 $v$ 及方向 $\Delta v$，步长为

$$
\alpha(v,\Delta v)=\min\left(1,\min_{i:\Delta v_i<0}\frac{-\gamma v_i}{\Delta v_i}\right).
$$

没有负方向时取 1。预测取 $\gamma=1$，校正取 $0.995$。用 $s$ 算出的原始步长更新 $z,s$，用 $y$ 算出的对偶步长更新 $\pi,y$。若校正步长中较小者低于 $10^{-14}$，返回 `StepTooSmall`。

每轮用消元前四类 KKT 残差的最大无穷范数检查收敛，阈值为 $10^{-7}$，最多更新 80 次。非有限残差或 Riccati 分解失败返回 `NumericalFailure`。各状态码见[自研 IPM 接口](../qp/primal_dual_ipm/primal_dual_ipm_solver.h)。

## 7. SQP 线搜索

QP 返回状态和控制增量。实际试探只将控制更新为 $u_k=\bar u_k+\alpha\delta u_k$，再用车辆模型从初始状态重新积分。这样可以直接检查非线性轨迹的代价和违反量。

线搜索从 $\alpha=1$ 开始，每次减半，最小为 $1/4096$。评价函数为

$$
\Phi=10^{-3}J+\rho\sum_{k,i}\max(0,g_{k,i}).
$$

其中 $J$ 是原始软代价。根据 QP 预测的目标变化和当前违反量按需提高罚系数。候选必须使评价函数严格下降并满足 Armijo 条件（系数 $10^{-4}$）。接受后，下一轮才重新匹配道路参考。

具体地，令 $V=\sum_{k,i}\max(0,g_{k,i})$，$L=\sum_k q_k^Td_k$，$B=\tfrac12\sum_k d_k^TH_kd_k$。罚系数初值为 10。当 $V>10^{-8}$ 时，用 $\max(\rho,(L+B)/(0.9V))$ 更新它。试探步必须同时满足 $\Delta\Phi<0$ 和 $\Delta\Phi\le 10^{-4}\alpha(L-\rho V)$。这一步使用全程违反量之和，判断可行性则用最大单项违反量。

| 返回状态 | 判定 |
|---|---|
| `ok` | 最大违反量不超过 `1e-5`，且各阶段增量的最大无穷范数不超过 `1e-3` |
| `feasible_stalled` | 已满足违反量阈值，线搜索没有找到可接受的步长 |
| `line_search_failed` | 违反量仍超限，线搜索也未成功 |
| `qp_<状态码>` | QP 后端未成功，返回其原始状态码 |
| `iteration_limit` | 达到 SQP 迭代上限 |

## 8. 热启动与工作区复用

- **官方 HPIPM**。同一次 SQP 求解内复用工作区。仅当前一个 QP 成功、约束布局兼容且无需重建工作区时，才以模式 2 复用原始变量、对偶变量和松弛变量。新一次 `Solve` 从冷启动开始。
- **自研 IPM**。每个 QP 都重新初始化，只在单轮 IPM 的预测与校正之间复用 Riccati 分解。
- **复现实验**。若需复现冷启动结果，应重新构建问题，因为位置限速项会保留上一轮匹配的道路里程。

## 9. 官方 HPIPM 与自研 IPM 对比

在 Apple M1 Pro、macOS 27.2、GCC 14.1 Release（`-O3`）上按第 2 节的 benchmark 命令运行。每组为一个场景和一种权重的组合，9 个场景 × 2 种权重，共 18 组。每个后端每组独立运行 20 次，轮换后端顺序。表中时间先在组内计算分位数，再将各组等权平均。

| 每次完整 SQP 求解 | 官方 HPIPM | 自研 IPM |
|---|---:|---:|
| 固定权重 P50（ms） | 6.68 | 8.92 |
| 自适应权重 P50（ms） | 6.24 | 8.00 |
| 全部组 P50（ms） | 6.46 | 8.46 |
| 全部组 P95（ms） | 6.76 | 8.76 |
| 其中 QP 后端累计耗时 P50（ms） | 5.16 | 7.16 |
| 平均 QP 尝试次数 | 9.17 | 9.17 |
| 平均累计 IPM 迭代次数 | 61.06 | 76.44 |
| 最大约束违反量 | 1.163e-7 | 1.163e-7 |
| `ok` 次数 | 340/360 | 340/360 |
| 几何通过次数 | 360/360 | 360/360 |

官方后端在 18 组中的完整求解 P50 均较低。两边在每组尝试的 QP 次数相同，耗时差主要出现在 QP 后端。两者的热启动和矩阵实现不同，单凭这组数据无法分离各自贡献。

两边动力学残差均为零，只有固定权重的 `left` 场景各 20 次返回 `feasible_stalled`，上表保留这些样本。按 `summary.csv` 各组首轮的独立复核值比较，18 组中最大的原始代价绝对差约为 $8.12\times10^{-5}$，出现在固定权重的 `tail` 场景。复核每次运行可查 `runs.csv`。

### 如何读结果

[对比程序](../../examples/solver_comparison.cpp) 独立复核最终轨迹。对同一场景和权重模式，评价器从相同的初始轨迹确定代价缩放，再按最终位置匹配参考。对比时使用 `metrics.csv` 的 `cost`，其中不含 AL 罚项、SQP 线搜索罚项或 QP 的数值缩放。

| 输出 | 读法 |
|---|---|
| `metrics.csv` 的 `ms` | 一次完整求解耗时，单位为毫秒。独立复核、写文件和进程启动不计入 |
| `build_ms`、`qp_ms`、`line_ms` | 同一次 SQP 求解中，所有轮次的建模、QP 后端调用和线搜索累计耗时。三者未覆盖初始化、参考匹配等工作 |
| `iterations`、`ipm` | SQP 的 QP 尝试次数和累计内点迭代次数。ALTRO 的 `iterations` 统计反向递推调用，两者不可直接等同 |
| `trajectory.csv` | 按时间排列的状态与控制，末点没有控制量 |
| `trace.csv` | SQP 各轮起点的累计耗时、代价和违反量，可用来定位停滞轮次 |

## 10. 实现细节与已知边界

### 求解器入口

先看 [SQPSolver](sqp_solver.h) 和 [GenerateTrajectory](sqp_solver.cpp)。车辆问题使用现有的六维状态、二维控制和双精度。调用方将 `BuildMotionProblem` 生成的问题移交给求解器，并在求解结束前保留场景及其 Frenet 坐标系。

```cpp
sqp::SQPSolver solver(std::move(problem), sqp::QPSolverType::HPIPM);
MixModel::States x_res_seq;
MixModel::Controls u_res_seq;
solver.Solve(x0, u0, x_res_seq, u_res_seq);
const auto status = solver.solver_status();
const auto &stats = solver.stats();
```

选择 `QPSolverType::PrimalDualIPM` 可将同一份增量 QP 交给自研内点法。若求解提前结束，输出为最后一次接受的轨迹。调用方应检查状态，QP 失败时可从 `stats.qp_status_code` 读取原始后端错误码。

| 任务 | 实现 | 数据的有效期 |
| --- | --- | --- |
| 非线性求解与线搜索 | [sqp_solver.cpp](sqp_solver.cpp) 和 [sqp_process.hpp](sqp_process.hpp) | 每次 Solve 重建已接受轨迹和候选轨迹，统计信息在下次调用时重置 |
| 轨迹评估 | [trajectory_evaluation.cpp](trajectory_evaluation.cpp) | 使用调用方准备的参考和权重，按候选位置重新计算限速 |
| 增量 QP | [ocp_qp_builder.cpp](ocp_qp_builder.cpp) 和 [ocp_qp.h](../qp/ocp_qp/ocp_qp.h) | 每轮在当前轨迹上组装，固定本轮各位置的限速上界 |
| 官方 HPIPM | [hpipm_solver.cpp](../qp/hpipm_solver/hpipm_solver.cpp) 和 [hpipm_constraint.cpp](../qp/hpipm_solver/hpipm_constraint.cpp) | 在同一次 SQP 求解内复用工作区，前一轮成功且约束布局兼容时才热启动 |
| 自研 IPM | [primal_dual_ipm_solver.cpp](../qp/primal_dual_ipm/primal_dual_ipm_solver.cpp) 和 [riccati_solver.cpp](../qp/primal_dual_ipm/riccati_solver.cpp) | 每个 QP 独立初始化，预测和校正共用本轮 Riccati 分解 |
| 对照实验 | [solver_comparison.cpp](../../examples/solver_comparison.cpp) | 求解和最终复核分别持有独立问题，输出原始代价、几何检查与计时 |

### 错误处理与复核边界

参数、场景、问题构造以及文件写入失败时，`sqp_mp` 向标准错误流输出原因并返回 1。几何检查未通过时返回 2。返回 0 表示完成求解与导出，是否收敛仍需检查 `metrics.csv` 的 `status`。

`SQPSolver::Solve` 在初始化失败时清空两条输出序列，并设置 `InvalidInput` 或 `InvalidInitialTrajectory`。开始迭代后，求值或 QP 构造失败分别返回 `EvaluationFailed` 和 `QPBuildFailed` 状态，保留最后接受的轨迹。`BuildQuadraticSubproblem` 和 `EvaluateTrajectory` 仅在成功时写入输出参数。

两种后端的 KKT 残差描述单次 QP。最终轨迹仍需经过非线性约束、动力学和几何复核。不同后端的原始状态码含义各自独立，排查时应同时记录后端名称与 `qp_status_code`。
