"""从脚本所在目录找原始 CSV，只读。Python 3.9+，不需要第三方库。"""
import csv
import math
from pathlib import Path


DATA = Path(__file__).resolve().parents[2] / "Simulation" / "Results"


def records(name):
    with (DATA / (name + ".csv")).open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def workspace():
    poses = records("直立工作空间")
    counts = [sum(int(r[key]) for r in poses)
              for key in ("可达方向数", "通过方向数", "筛选方向数")]
    print(f"终点扫描  {len(poses)} 个位置 × 24 个方向，有解、几何通过、筛选通过分别为 {counts}")
    grid = records("直立128点连续复算")
    exists = [r for r in grid if r["正向有解"] == "1"]
    continuous = [r for r in exists if r["连续选支"] == r["区间通过"] == "1"]
    print(f"扫转  共 {len(grid)} 点，径向有解 {len(exists)}，整段几何通过 {len(continuous)}")
    worst_k = max(float(r["κ上界"]) for r in continuous)
    worst_tilt = max(float(r["偏离铅垂上界deg"]) for r in continuous)
    print(f"几何通过组中，最大的 κ 上界 {worst_k:.4f}，最大的倾角上界 {worst_tilt:.7f}°")
    print("保持条件数和倾角门槛，仅改变额外关节余量")
    for deg in (0, 3, 5, 8, 10):
        passed = [r for r in continuous if float(r["最小余量deg"]) >= deg
                  and float(r["κ上界"]) <= 30 and float(r["偏离铅垂上界deg"]) < .01]
        print(f"  至少 {deg:2d}°  {len(passed):3d} 个点")
        if deg == 5:
            saved = {(r["R"], r["Z"]) for r in grid if r["通过推荐筛选"] == "1"}
            assert saved == {(r["R"], r["Z"]) for r in passed}, "筛选结果与原记录不符"
    print("这些是独立扫转，未检查任意两点间的转场。")


def slowdown():
    # 相同路径按时间等比例拉长。速度乘 1/s，惯性项与二次速度项乘 1/s²。
    # 用每一时刻的有符号力矩重组后取峰值，不能直接用峰值相减。
    cycle = records("cycle_1ms")
    print(f"\n原循环 {len(cycle)} 个样本，时长 {cycle[-1]['时间s']} s")
    print("同一路径用时翻倍，假设无摩擦、无速度相关损耗，未重跑动力学")
    print("轴   原峰值   半速峰值   原峰值时刻    同时刻重力矩    原最大速度")
    print("     N·m      N·m          s            N·m            °/s")
    for j in range(1, 7):
        tau, grav, vel = [f"J{j}_" + key for key in ("Nm", "重力Nm", "deg_s")]
        peak = max(cycle, key=lambda r: abs(float(r[tau])))
        slow = max(abs(float(r[grav]) + (float(r[tau]) - float(r[grav])) / 4)
                   for r in cycle)
        speed = max(abs(float(r[vel])) for r in cycle)
        print(f"J{j}  {abs(float(peak[tau])):8.5f}  {slow:8.5f}    "
              f"{float(peak['时间s']):7.3f}        {float(peak[grav]):9.5f}       {speed:7.3f}")
    hold = min(cycle, key=lambda r: abs(float(r["时间s"]) - 2.8))
    print(f"停留样本 t={hold['时间s']} s，J2 速度 {float(hold['J2_deg_s']):.2f} °/s，"
          f"保持力矩绝对值 {abs(float(hold['J2_Nm'])):.4f} N·m")


def sag():
    table = {(r["位置"], r["肩肘刚度Nm_rad"]): r
             for r in records("整机凝聚静力与模态") if r["网格"] == "2"}
    poses = records("静力姿态与力矩")
    print("\n细网格下，J2、J3 驱动柔度引起的额外下沉，单位 mm")
    differences = []
    for k in (2000, 5000):
        print(f"两轴各 {k} N·m/rad    肩部       肘部       手算合计   模型差值")
        for row in poses:
            name = row["姿态"]
            yaw, arm = [math.radians(float(row[j])) for j in ("J1", "J2")]
            # P 在肩肘运动平面内沿径向的有符号投影。J2 至 J3 轴距 250 mm。
            r2 = float(row["X"]) * math.cos(yaw) + float(row["Y"]) * math.sin(yaw)
            r3 = r2 - 250 * math.cos(arm)
            shoulder = r2 * float(row["τ2"]) / k
            elbow = r3 * float(row["τ3"]) / k
            predicted = shoulder + elbow
            model = (float(table[name, str(k)]["负载总下沉mm"])
                     - float(table[name, "锁定"]["负载总下沉mm"]))
            differences.append(abs(predicted - model))
            print(f"  {name}             {shoulder:10.5f} {elbow:10.5f} "
                  f"{predicted:10.5f} {model:10.5f}")
    print(f"共 {len(differences)} 组，最大差 {max(differences):.3g} mm。只检验线性扭簧的附加项。")
    print("\n同一名义中点，两个扫转端点分别静置时，变形后位置的差")
    ends = {r["姿态"]: r for r in poses if r["姿态"] in ("向左", "向右")}
    for k in ("锁定", "5000", "2000"):
        xyz = [[float(ends[end][axis]) + float(table[end, k][disp])
                for axis, disp in zip(("X", "Y", "Z"), ("dx_mm", "dy_mm", "dz_mm"))]
               for end in ("向左", "向右")]
        print(f"  {k}  两点三维距离 {math.dist(*xyz):.4f} mm")
    print("静态位置差与绝对下沉不同。两点对照不能给出运动全过程的最大误差。")


if __name__ == "__main__":
    workspace()
    slowdown()
    sag()
