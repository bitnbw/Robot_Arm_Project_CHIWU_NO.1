# Python 复算指南

[首页](../../README.md) · [原理与推导](../../docs/principles.md) · [数据表](../../Simulation/Results/README.md)

以下命令均从仓库根目录开始。保留 `Software/Python` 下各子目录的相对位置，脚本按自身路径查找几何、质量和轨迹输入。

## 只读核对

```bash
python Software/Python/review.py
```

只需要 Python 3.9 或更高版本的标准库。[review.py](review.py)读取归档 CSV。输出应包含径向有解 109 点、连续几何通过 108 点、预留 5° 时通过 88 点，循环 16,881 个采样，J2 峰值约 9.23638 N·m。后半段比较半速力矩和两种肩肘刚度。

## 重跑直立方案

复算环境为 Windows、Python 3.12。建议在独立虚拟环境安装[求解依赖](requirements.txt)。几何碰撞模块导入名为 `fcl`，对应安装包为 `python-fcl`。

```powershell
python -m pip install -r Software/Python/requirements.txt
python Software/Python/HY直立/upright.py
python Software/Python/HY直立/workspace.py
python Software/Python/HY直立/plan.py
python -c "import sys; sys.path.insert(0, 'Software/Python/HY直立'); from plan import grid; grid()"
python Software/Python/HY直立/dynamics_check.py
python Software/Python/HY直立/reach600.py
python Software/Python/HY直立/static_modes.py
python Software/Python/HY直立/display.py
```

输出进入项目根目录的 `build/`，不覆盖归档表。`plan.py` 生成轨迹节点、时间律和采样数据，`grid()` 另外执行 128 点连续扫转检查。后续脚本优先使用 `build/` 中的输入，缺少时回读随附基线。改变几何或载荷后，按上面的顺序完整重跑，避免混用不同版本的中间数据。

| 内容 | 关键文件 |
| --- | --- |
| 安装尺寸、质量和碰撞外包 | [upright.py](HY直立/upright.py) 的 `Mount` 类。几何变更后同步修订 STEP、显示网格和标注 |
| 终点工作区与连续路径 | [workspace.py](HY直立/workspace.py) · [plan.py](HY直立/plan.py) · [reach600.py](HY直立/reach600.py) |
| 雅可比、逆解、定时与逆动力学 | [hyjac.py](HY雅可比/hyjac.py) · [ik.py](HY轨迹/ik.py) · [timing.py](HY轨迹/timing.py) · [dynamics_check.py](HY直立/dynamics_check.py) |
| 原生几何与质量输入 | [HY六轴](HY六轴/) 内有三角面、变换和包围盒。[HY工作空间](HY工作空间/)负责筛查。[大臂更新](大臂更新/)提供质量与惯量基础模型 |
| 结构 | [static_modes.py](HY直立/static_modes.py) 使用 `fe1.npz`、`fe2.npz` 和两组组件描述。未附生成凝聚矩阵前的完整实体网格 |
| 生成交互页面 | [display.py](HY直立/display.py) 读取 [viewer.in](HY直立/viewer.in) 和显示网格，输出 `build/直立麦克风回放.html` |

## 输入数据与版本

`HY直立` 下的脚本是本次复算入口。其他目录提供被导入的函数和数据，其中部分脚本保留了旧版独立实验的入口，所需历史缓存未纳入本目录。

[parts.tsv](HY六轴/parts.tsv) 的 `file` 列只保留文件名，用于识别零件。三角面数据按新版 ID 命名。面片数见 [CAD 实例索引](../../CAD/实例索引.csv)，其中 404 个有体积的原零件实例对应 404 个非空网格。`tri/48.bin` 对应 J3 电机中没有可用实体的导入件，原文件为零字节。回读记录中的第 405 个实体是后加的 J6 参考盘。

## 可选输出

在 Windows 使用微软雅黑绘图。Gmsh 生成末端概念件。最后一条命令需 Node.js，测试上一步生成的回放文件。

```powershell
python -m pip install -r Software/Python/requirements-export.txt
python Software/Python/HY直立/figures.py
python Software/Python/HY直立/mount_cad.py
node Software/Control/test_player.js build/直立麦克风回放.html
```

测试仓库自带的回放可直接运行 `node Software/Control/test_player.js`。
