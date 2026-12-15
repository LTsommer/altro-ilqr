# 横纵向耦合 SQP 对照实验

在仓库根目录构建，使用支持浮点 `std::from_chars` 的 C++17 编译器。下例适用于本机 Apple Silicon 和 Homebrew GCC 14。初次配置在构建目录下载并校验 BLASFEO 和 HPIPM 0.1.4。离线时用 CMake 的 `FETCHCONTENT_SOURCE_DIR_BLASFEO` 与 `FETCHCONTENT_SOURCE_DIR_HPIPM` 指向对应的解压目录。

```sh
cmake -S hpipm -B build/hpipm -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=/opt/homebrew/bin/g++-14 -DCMAKE_C_COMPILER=/usr/bin/clang
cmake --build build/hpipm -j 5
ctest --test-dir build/hpipm --output-on-failure
build/hpipm/sqp_mp official default adaptive build/run
python3 benchmark/altro_vs_hpipm/run_benchmark.py build/hpipm/sqp_mp build/bench --repeats 5
python3 -B benchmark/altro_vs_hpipm/plot_results.py build/bench --weights adaptive --scene-dir build/hpipm/altro/scenarios/default
```

绘图需要 matplotlib。若两次实验使用相同物理场景，执行
`python3 -B benchmark/altro_vs_hpipm/compare_clearance.py BEFORE AFTER --scenes build/hpipm/altro/scenarios`。
脚本对每个障碍物分别寻找车身扫掠的最近位置，并在该位置同时计算对侧物理边缘净距。

## 从场景到轨迹

- 选择 `al`、`altro`、`official` 或 `native`。四者共享 mp.conf、初始控制和真实几何。用 `fixed` 或 `adaptive` 选择权重。耗时覆盖求解过程，独立复核和写文件在计时之外。
- 在 `altro/scenarios/mp_scenarios.h` 中用 `{内缩米数, ObstacleType}` 描述左、右及尾部静态物体。未标注类型的非零内缩按 Unknown 处理。例子为 `MpScenario{"example", 8.0, {1.2, ObstacleType::ParkedVehicle}, {0.8, ObstacleType::FixedObject}, {}, 0.0, 0.45}`。末两项为左右白实线距离物理边缘的内缩量。零表示该侧未提供标线。
- 全部静态物体的车身净距最低为 0.15 m。根据同一站点两侧剩余空间再给每个受影响侧分配最多 0.05 m 的离散采样余量。沿参考线前后 2 m 逐渐收放规划边界，原几何不变。白实线只影响软偏好，物理路沿仍约束车身。偏好距离见 `ObstacleComfort`，是场景实验参数。
- 查看 `metrics.csv` 中的 status、violation、dynamics 和 geometry。feasible_stalled 表示线搜索停滞但满足可行性阈值。geometry 对相邻车心连线做圆形扫掠，未通过则命令返回 2，输出仅供诊断。geometry 与求解器收敛分开统计。


## 错误处理

参数、场景、问题构造以及文件写入失败时，`sqp_mp` 向标准错误流输出原因并返回 1。几何检查未通过时返回 2。返回 0 表示完成求解与导出，是否收敛仍需检查 `metrics.csv` 的 `status`。

`SQPSolver::Solve` 在初始化失败时清空两条输出序列，并设置 `InvalidInput` 或 `InvalidInitialTrajectory`。开始迭代后，求值或 QP 构造失败分别返回 `EvaluationFailed` 和 `QPBuildFailed` 状态，保留最后接受的轨迹。`BuildQuadraticSubproblem` 和 `EvaluateTrajectory` 仅在成功时写入输出参数。

## 求解器入口

先看 [SQPSolver](sqp/sqp_solver.h) 和 [GenerateTrajectory](sqp/sqp_solver.cpp)。车辆问题使用现有的六维状态、二维控制和双精度。调用方将 `BuildMotionProblem` 生成的问题移交给求解器，并在求解结束前保留场景及其 Frenet 坐标系。

```cpp
sqp::SQPSolver solver(std::move(problem), sqp::QPSolverType::HPIPM);
MixModel::States x_res_seq;
MixModel::Controls u_res_seq;
solver.Solve(x0, u0, x_res_seq, u_res_seq);
const auto status = solver.GetSolverStatus();
const auto &stats = solver.Stats();
```

选择 `QPSolverType::PrimalDualIPM` 可将同一份增量 QP 交给自研内点法。若求解提前结束，输出为最后一次接受的轨迹。调用方应检查状态，QP 失败时可从 `stats.qp_status_code` 读取原始后端错误码。

| 任务 | 实现 | 数据的有效期 |
| --- | --- | --- |
| 非线性求解与线搜索 | [sqp_solver.cpp](sqp/sqp_solver.cpp) 和 [sqp_process.hpp](sqp/sqp_process.hpp) | 每次 Solve 重建已接受轨迹和候选轨迹，统计信息在下次调用时重置 |
| 轨迹评估 | [trajectory_evaluation.cpp](sqp/trajectory_evaluation.cpp) | 使用调用方准备的参考和权重，按候选位置重新计算限速 |
| 增量 QP | [ocp_qp_builder.cpp](sqp/ocp_qp_builder.cpp) 和 [ocp_qp.h](ocp_qp/ocp_qp.h) | 每轮在当前轨迹上组装，固定本轮各位置的限速上界 |
| 官方 HPIPM | [hpipm_solver.cpp](hpipm_solver/hpipm_solver.cpp) 和 [hpipm_constraint.cpp](hpipm_solver/hpipm_constraint.cpp) | 在同一次 SQP 求解内复用工作区，前一轮成功且约束布局兼容时才热启动 |
| 自研 IPM | [primal_dual_ipm_solver.cpp](primal_dual_ipm/primal_dual_ipm_solver.cpp) 和 [riccati_solver.cpp](primal_dual_ipm/riccati_solver.cpp) | 每个 QP 独立初始化，预测和校正共用本轮 Riccati 分解 |
| 对照实验 | [solver_comparison.cpp](common/solver_comparison.cpp) | 求解和最终复核分别持有独立问题，输出原始代价、几何检查与计时 |

QP 中每个阶段的增量按 `[dx, du]` 排列，初始状态增量固定为零，终端仅有 `dx`。HPIPM 原生的 `[du, dx]` 索引转换只在适配层处理。若需复现冷启动结果，应重新构建问题，因为位置限速项会保留上一轮匹配的道路里程。
