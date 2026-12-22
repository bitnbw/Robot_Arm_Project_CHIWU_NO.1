# 池物一号 · 六轴麦克风机械臂

桌面录音时，怎样让一支 AT2020 转向说话者，同时保持直立、机身中点不动？池物一号用六个旋转关节协调底座、肩、肘和手腕，让麦克风平移、升降，并在原地左右各转 45°。

![池物一号的三种仿真姿态，从左到右为准备位、保姿平移终点和扫转起端](Images/overall_render.png)

**进度**　已完成 HY 方案的 CAD 建模和直立侧接离线仿真，尚未试装。下文的 1 kg 是末端设计载荷，所有性能数据均来自模型。

[三维回放](Simulation/Kinematics/playback.html) · [机械设计](docs/project_overview.md) · [运动学](docs/kinematics.md) · [18 份仿真专题](docs/reports/README.md) · [开发记录](docs/development_log.md)

## 先看一次转向

下载 [playback.html](Simulation/Kinematics/playback.html)，用浏览器在本地打开。模型、轨迹和曲线都在这个文件里。点选 **水平扫转 ±45°**，观察麦克风侧面的金色标记。再切到 **反例 · 仅插补首尾**，对比机身中点的移动。

短叉从侧面接到防震架外圈。要让麦克风在原地转过 90°，腕心必须沿半径 162 mm 的圆弧移动，起点和终点相距约 **229 mm**。只让六个关节各自从起点转到终点，中途会偏移约 77 mm。沿目标姿态逐点求逆解，才能让手腕绕着麦克风走。

[![三维回放界面，左侧显示姿态和中点，右侧同步显示六轴状态和曲线](Images/playback.png)](Simulation/Kinematics/playback.html)

## 这版设计通过了哪些检查

| 问题 | 当前仿真结果 | 数据 |
| --- | --- | --- |
| 哪些位置能连续扫转？ | 128 个位置中，108 个通过连续几何检查，88 个同时满足关节余量、条件数和倾角要求 | [格点分布](Images/simulation.png) · [未通过的 40 点](Simulation/Results/直立扫转未通过的40个格点.csv) |
| 一轮动作需要多久？ | 平移往返、抬升 50 mm 往返、扫转并回正，共 16.88 s。其中 90° 扫转用时 3.64 s | [分段时刻](Software/Control/循环分段.csv) |
| 哪些关节值得关注？ | J2 输出力矩绝对峰值 9.236 N·m。J4 峰速 74.53°/s，接近 75°/s 的仿真设定 | [动力学明细](Simulation/Results/六轴动力学.csv) |
| 负载会让话筒下沉多少？ | 准备位、关节锁定时为 0.853 mm。假设肩肘刚度均为 2,000 N·m/rad，下沉约 2.38 mm | [静力与模态](Simulation/Structural/README.md) |

每个格点都独立计算，任意两点之间的转场还要另验。时序从准备位开始，未包含上电回零。**轨迹仅供离线分析，不能直接下发驱动器。**

## 打开工程

| 想做什么 | 从这里开始 |
| --- | --- |
| 了解设计取舍 | [需求与边界](docs/design_requirements.md) · [从原理到验证](docs/principles.md) · [直立方案复算说明](docs/upright.md) |
| 查看原生装配 | 保留整个 [CAD/Assembly](CAD/Assembly/) 目录，用 SolidWorks 打开 [池物一号_HY_六轴.SLDASM](CAD/Assembly/池物一号_HY_六轴.SLDASM) |
| 用通用 CAD 看结构 | [准备位的 35 个承力实体](CAD/Export/01_ready.step) · [单独的末端布局](CAD/Export/HY_Upright_layout.step) · [模型说明](CAD/README.md) |
| 复核数据或重跑模型 | [Python 复算指南](Software/Python/README.md) · [仿真数据索引](Simulation/Results/README.md) · [离线轨迹字段](Software/Control/README.md) |
| 接着做样机 | [试装交接与待验证项](Handover/交接.md) |

在项目根目录运行以下命令，使用 Python 标准库即可复核工作区计数、半速力矩与关节柔度对下沉的影响。

```bash
python Software/Python/review.py
```
