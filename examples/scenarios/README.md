# mp 自适应权重对照实验

从仓库根目录运行。以下示例使用共享预设 `default`，本机使用 `release` 时将 `build/default` 换为 `build/release`。

```sh
build/default/bin/mp --scenario list
out=$(mktemp -d)
build/default/bin/mp "$out" --scenario default --weights adaptive --summary
python3 examples/scenarios/compare.py build/default/bin/mp "$out/matrix" --repeat 5 --all-backends
```

直接运行 `build/default/bin/mp` 使用连续窄道、Riccati、预测式活动集和完整自适应调权。默认 [mp.conf](../../config/mp.conf) 对应六维组合 C 的 `C-dot_kappa30000`，全程只跟踪道路法向偏差，终点附加走廊横向代价 147000，进度系数 500，欠速系数 0.2，曲率变化率基础权重 30000。分段转向惩罚和 MFOB 横向 jerk 软代价仍为可选项。

复现切换前的默认结果可用 `build/default/bin/mp "$out" --config config/mp_xy.conf --weights fixed`。仅指定 `--weights fixed` 会保留新代价组合并关闭自适应调权。

场景定义见 [mp_scenarios.h](mp_scenarios.h)。原有 8 个场景共用一条弯道，改变起点速度和两组边界内缩量。新增 tail 从第 35 号边界样本起再向内收窄左侧 0.85 m，用于检验终点仍有障碍物时的目标。每个场景内三种模式共用相同几何、速度目标和硬约束。不同起点速度会影响原示例的道路采样位置。

| `--weights` | 作用 |
|---|---|
| `fixed` | 直接使用所选配置中的权重 |
| `local` | 按道路位置调整参考点偏差和曲率变化率，按起点速度调整纵向 jerk |
| `adaptive` | 在 local 基础上，首次求导前按初始轨迹各软代价的总和缩权一次 |

## 投影与参考复核

六维 mp 默认使用 `--active-set predictive`。在同一线性化点收集一次原始约束。先求等式和已违反行的修正方向，再检查每个可行不等式的预测值 g + gx·dx + gu·du。预测越界时保留有符号的 g 加入工作集，重求后移入可行域的候选行可以释放。每个阻尼尝试最多额外求解 8 次，集合重复或超预算时放弃该方向。Riccati 的控制增量包含反馈项，KKT 后端直接返回控制增量。

每轮投影使用固定参考。投影后重新按输出位置匹配参考并复核约束，仍超限时只在误差严格下降的条件下继续修正，共享原有 30 步预算。单次方向重求不计作已接受的投影步。匹配失败、跳过投影和超预算均不能通过 mp 的验收。旧的选行策略可以用 `--active-set 0.05` 或 `--active-set 0.001` 对照，最终复核仍然执行。

## 航向与间距

默认 `heading` 在 costs 中。使用当前候选点的 XY 位置匹配原始中心线的最近闭线段，按未夹紧的投影比例和最短角插值相邻两段航向。参考几何在构造期固定，计算代价时用当前候选状态，梯度和 Gauss–Newton Hessian 包含 x、y、θ。匹配到最后一段而缺少下一个参考角时，该点及本轮轨迹后续点停用，下一次从第 0 点重新开始。

普通点系数为 `weight.heading × dt / 0.2`，终点为 `5 × weight.heading`，之后都使用相同的初值缩放。当前默认 `weight.heading=12000`，终点为 60000。将其改为 10 即可测试 QPlanner 普通站点默认尺度 10 / 50。mp 使用一条道路中心线同时提供站点及参考方向，遍历折线选段，等距时保留先遇到的段。当前示例的站点增益为 1，没有路线目的地或精停增强。输出 `mp_recheck.csv` 中的航向误差始终相对于最终位置的道路样条切线，便于不同模型之间同口径比较。

旧配置仍可通过 `--config` 在 constraints 中注册 heading，使用原有 yaw_diff 上下限及 constraint.heading 的乘子和罚因子。旧配置未指定软航向项时无需 weight.heading。

local 和 adaptive 模式下，示例中构成静态障碍物的内缩侧使用 0.4 m 期望余量，普通边界保持 0.3 m。左右侧使用与安全边界相同的里程索引。固定权重模式保留原有 0.3 m。所有模式的采样点最小安全余量仍为 0.1 m。独立扫圆检查的是相邻轨迹点之间有无接触，连续路径的实际净距可能小于采样点要求，需分别查看 node_slack_m 与 clearance_m。

## 如何读逐点权重

`--summary` 会输出排除增广拉格朗日约束项的软代价分解，另写入 `mp_weights.csv`。各行与 `mp_trajectory.csv` 的时间点对应。末行缺少控制量，因此依赖控制的三项留空。表中权重沿用投影阶段使用的最后一组参考匹配。初值和最终值的参考点可能不同。

- 在每轮 AL 外循环中，按轨迹点的道路里程匹配边界，读取同一边界样本的两个倍率。内层 iLQR 及线搜索期间固定。默认配置的偏差系数作用于法向偏差平方，旧 XY 配置作用于平面距离平方。
- [道路调权曲线](../../motion_planning/adaptive_weight.cpp) 使用分段线性插值。扣除车宽及两侧最小余量后，剩余空间为 0.2、0.6、1.0、1.4 m 时，参考点偏差倍率分别为 0.1、0.5、0.8、1。道路曲率绝对值从 0.02 增至 0.08 m⁻¹ 时，曲率变化率倍率从 1 降至 0.5。区间外保持端点值。
- 起点速度严格小于 0.5 m/s 时，整段纵向 jerk 系数乘 0.5。可用 launch 与 threshold 检查分界。
- 初始分项代价 C 已含场景和局部倍率，包含该项有效的终点。在 49 个控制区间的示例上试用 T = 240000。C > T 时该项整段再乘 T/C，否则乘 1。此阈值基于示例场景试验，改变时域、采样或标定后需重新评估。

启用 `--summary` 后，`mp_recheck.csv` 按最终道路匹配记录实际航向差及左右侧相对最小距离的剩余量。frozen 是最后一次投影使用的参考下的违反量，first_fresh 和 fresh 分别记录第一次及最终重新匹配后的违反量。corrections 只记录复核触发的修正轮次。

## AL-iLQR 分段计时与航向匹配

`mp --summary` 会在求解器停表后打印计时和计数。比较版本时保持场景、配置、后端与编译参数一致。AL 计时从初始轨迹生成后开始，涵盖 AL 外循环和最后的约束复核。ALTRO 总时间还包括初始轨迹生成、投影与动力学复核。

- `AL-iLQR us` 依次为导数计算、反向计算、前向线搜索、外循环参考刷新与初始代价统计的累计微秒数。各项不含内层迭代开始时的轨迹备份、乘子更新等工作，合计可能小于 AL 总时间。
- `AL-iLQR counts` 依次为外循环次数、反向计算调用次数、实际重算导数的次数、线搜索调用次数、试探步长次数。保留旧的 `AL-iLQR iterations` 字段供历史脚本使用。它在循环尾部计数，遇到 `break` 会少计，分析工作量时请看新的调用次数。
- `Heading searches` 和 `Heading cache hits` 统计本次 mp 进程中该航向代价实例的最近段查询与复用次数，含初始轨迹、投影和最终软代价报告，截止到逐点权重导出之前。仅在同一时间步的 XY 完全相同时复用固定参考线的插值航向和导数。实际航向残差、权重、末段截断仍按当前调用确定。
- `Heading segment checks` 统计查询时实际执行的点到线段测距次数。参考线按每 8 段预存坐标范围，包含组内首尾端点。上次匹配段在新位置的距离提供搜索上界。只有整组在某个坐标轴上的最小间隔严格超过上界和舍入余量时才跳过。等距时仍选择参考线顺序靠前的段。

## 验收口径

`compare.py` 需要 Python 3.9 及以上版本，仅使用标准库。请指定新输出目录。脚本保留每种组合最后一次运行的 CSV、路径校验 JSON 及日志，并写出 `summary.csv`。耗时为求解器内部计时的中位数，包含首次代价统计开销。纵向 jerk 统计去掉末行重复控制量。横向 jerk 使用本模型的 2vaκ + v²κ̇。

几何净距为半径 1 m 的圆沿轨迹线段扫过后的最小余量。脚本要求程序退出正常、投影收敛、最终匹配通过、动力学残差及最终违反量小于 1e-6、左右节点余量合格、独立几何检查通过。任一组合未通过时，脚本保留结果并返回 1。

脚本默认只跑 Riccati，`--all-backends` 另外运行两种 KKT 后端。可传入 `--config` 和 `--active-set` 选择对照条件。多后端输出目录为 `后端/场景/权重模式`。CTest 覆盖 9 个场景的完整调权模式和新旧航向配置，完整矩阵另行运行。

## 末端与纵向代价实验

用 [optimizer_experiments.py](optimizer_experiments.py) 从保留的 [mp_xy.conf](../../config/mp_xy.conf) 生成对照配置，实验中的 `base` 始终指旧 XY 基线。默认跑 Riccati 和 adaptive，带 `--matrix` 时每套配置覆盖 9 个场景、3 个后端和 3 种权重模式。指定子集时仍会跑基线。每套配置保留输入、曲线和复核日志，输出目录需要是新目录。任一组合未通过，脚本会在全部跑完后返回 1。全量扫描包含刻意放宽欠速代价和加大进度权重的极端对照。

```sh
out=$(mktemp -d)
python3 -B examples/scenarios/optimizer_experiments.py build/default/bin/mp "$out/selected" --matrix \
    --profiles mix50-1000 match1000 latmix50
python3 -B examples/scenarios/optimizer_experiments.py build/default/bin/mp "$out/all" --matrix
```

| 配置名 | 和基线相比的变化 |
|---|---|
| `endB` | 末端额外加横向二次代价，目标为中心线，附加系数为 (B−1) × weight.ref_offset。B 取 2、5、10、20、50、100、250。原有偏差项仍按局部道路倍率调节，B 表示标称总倍率 |
| `lat` | 将全程 XY 偏差项替换为道路法向偏差，沿用原局部倍率 |
| `corrB` | 仅把 endB 附加项的目标改为静态走廊内最接近 0 的横向位置。两侧扣除车宽的一半与原有舒适余量，区间交叉时取中点。用 tail 与 endB 配对 |
| `speedG-P` | 正目标速度下，欠速的二次代价乘 G，超速系数保持原值。终点里程用 P 加权的 Huber 损失，转折点 4 m，P 为 0 则省略该项 |
| `mixB-P` | corrB 与 speed0.2-P 组合，保留 XY 偏差 |
| `latB`、`latmixB`、`matchP` | 使用纯横向偏差，依次搭配 corrB、mixB-500、mix50-P |

末端里程目标取现有速度包络前向积分的终值，上限为参考线长度。代价中用最近一次匹配的 s 加局部切向位移近似里程。法向、切向及走廊目标在内层求解时固定，随外层匹配刷新。软代价与其他项共用初值缩放机制。未添加硬约束，未改动初值、速度包络或投影。上述目标用于本示例的对照实验，尚未接入上游末端意图。

`mp_initial.csv` 保存首行初始状态和逐段控制初值。脚本将该文件和道路 CSV 与同一场景、后端和权重模式的基线逐字节核对。`mp_diagnostics.csv` 按最终匹配输出 s、沿道路左法线的有符号偏移 l 和真实速度目标 target_v。原轨迹文件中的 ref_v 是生成参考时的速度。权重 CSV 记录基础系数与缩放，欠速分段系数需按实际速度和 target_v 判断。

`metrics.csv` 中 l、vl、theta_deg 是末点横向偏移、相对道路横向速度和航向差。corridor 给出该处走廊目标，goal_error 衡量对走廊的绝对误差。tail_vl 为最后 1 秒内 6 个采样点的横向速度均方根，lat_rms 为全段横向 jerk 均方根。ds 是道路里程增量，distance 是车心折线长度。passed 同时检查投影、最终匹配、动力学、节点余量与连续扫圆。查看候选结果时先过滤 passed 为 False 的组合，并按场景核对行驶距离、净距及末端运动趋势。

## 连续绕障与转向代价

```sh
out=$(mktemp -d)
python3 -B examples/scenarios/optimizer_experiments.py build/default/bin/mp "$out/steering" --steering --matrix
```

`--steering` 使用组合 C（latmix50）为主要对照。base 是默认配置，rate 仅加曲率变化率分段惩罚，jerk 仅开启 MFOB 的横向 jerk 软代价与 Gauss–Newton 近似，both 同时启用两项。参数后缀表示相对 C 或 both 单独改变的系数，p 表示进度。rate30 与 jerk30 分别在转向权重 30000 下单独启用一项。scaled 在 both 基础上取转向权重 30000、横向 jerk 权重 10。该换算只按纵向 jerk 名义系数对齐相对比例，原有局部倍率和初值缩放仍生效。

可选配置只影响 mp 已注册的运行代价，均使用原有权重字段作为有效系数 w。

- `dot_kappa.model=quadratic` 为原式。`cascade` 时令 q 为控制 κ̇，代价是 0.5 w [q² + 15 max(0, |q| − 0.045)²]。等于阈值时使用基础项 Hessian。
- `lat_jerk.model=derivative` 为原式。`mfob` 时残差为 3vaκ + v²κ̇，代价为 0.5 w r²，Hessian 取 w JᵀJ。硬约束、原有 jerk 统计与区间复核仍用 2vaκ + v²κ̇。六维模型没有独立 κ̈ 控制，未引入二阶转向项。
- `segment_dk_ds` 在起点后 12–36 m 道路区间内评估 |dκ/dℓ| 峰值。道路投影里程仅用于线性裁剪，ℓ 为车辆实际弧长。各段按 κ̇/v 计算，检查段内最低速度，区间未覆盖或存在非正速度则留空。`segment_jerk_5` 和 `segment_rms_5` 是统一 5 m/s 匀速重算的横向 jerk 绝对峰值和弧长加权均方根。RMS 对每个裁剪区间做 20 份中点积分。
- `jerk_10ms` 和 `mfob_10ms` 分别为两种口径全程加密采样的绝对峰值。每个 0.2 s 区间均分 20 份，控制切换点两侧分别计算。`near_limit_s` 累计 |v²κ| ≥ 1.99 m/s² 的时间，按左端采样估算。这些是诊断指标，原有通过判据仍基于离散节点与独立几何检查。
