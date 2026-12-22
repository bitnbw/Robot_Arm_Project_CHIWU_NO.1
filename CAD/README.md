# CAD 模型索引

[首页](../README.md) · [侧接尺寸](../Images/assembly.png) · [试装清单](../Handover/交接.md)

## SolidWorks 六轴装配

用 SolidWorks 2021 打开 **[Assembly/池物一号_HY_六轴.SLDASM](Assembly/池物一号_HY_六轴.SLDASM)**。这是独立的六轴装配，末端止于 J6 输出参考盘。防震架、机身和插头占位另见下面的侧接概念件。

**请保留 Assembly 目录内的原文件名和同级位置。** 交付包包含 16 个装配文件、65 个零件文件和 2 个 STEP/STP 参考文件。部分轴承、紧固件与 J3 电机零件有原名和 `HY_` 前缀两套副本，便于 SolidWorks 解析原引用。16 对文件的内容已逐一核对。

- [外部引用核对表](外部引用核对.csv)列出 7 个 Toolbox 文件和 9 个 J3 电机文件。
- [实例索引](实例索引.csv)按刚体组和实例编号定位零件。实例编号 98、99 均使用 [98_HY 侧板](Assembly/HY_98_HY.step)。
- 换机后先核对引用来源和缺件，再强制重建，检查 12 个有效配合及 6 个未锁转同心配合。[既有回读记录](../Simulation/Kinematics/Native/位姿复核.csv)仅覆盖基准位、六轴单动和前两个联动节点。

## 通用 STEP

| 文件 | 内容与坐标 |
| --- | --- |
| [HY_Upright_layout.step](Export/HY_Upright_layout.step) | 末端概念总成。短叉、带耳外圈、机身与插头占位共 4 个实体。局部原点为 J6 输出盘外平面中心 |
| [HY_Fork_blank.step](Parts/HY_Fork_blank.step) · [HY_Disk_reference.step](Parts/HY_Disk_reference.step) | 单独短叉毛坯和输出参考盘。短叉尚未开孔，参考盘用于定位 |
| [01_ready.step](Export/01_ready.step) | 准备位的 35 个承力实体，采用基座全局坐标。电机等部件和末端的质量在[结构输入表](../Simulation/Structural/ANSYS/05_masses.csv)中另计 |
| [02_pan_start.step](Export/02_pan_start.step) · [03_pan_end.step](Export/03_pan_end.step) | 水平扫转起端与末端 |
| [04_move_end.step](Export/04_move_end.step) · [05_lift_end.step](Export/05_lift_end.step) | 平移终点与抬升终点 |
| [06_reach.step](Export/06_reach.step) | 单独远伸载荷工况，J2、J6 位于边界，未加入循环 |

六个姿态分别导入，勿相互叠加。结构 STEP 只保留承力几何，完整运动关系见原生装配。侧接概念件使用局部坐标，装配时按输出盘端面和轴线配准，再确定外圈朝向。局部 X、Y、Z 在 HY 工具系中分别对应 x₆、−y₆、−z₆。详见[安装定义](../docs/upright.md)。
