# 调蓄水槽离线预演工具（Fixture008）

面向厂区降雨前闸门启闭计划的**离线**预演与约束核验。工具只产出预演报告和
可独立验证的开度/等待区间，**不直接操作真实设备**；现场闸门仍由现场管理负责。

## 物理与数值模型

- `src/rehearse/swe1d.hpp`：一维狭槽浅水有限体积求解器
  - HLLC 黎曼解（含单侧干床波速与干态零通量保护），干床不凭空造水
  - Audusse 静水守恒重构 + 逐单元重力源项，静水（含干湿过渡）机器精度平衡
  - minmod MUSCL 二阶 + SSP-RK2；干锋邻域自动收紧 CFL 保证水锋定位
  - 闸门为内边界，孔流律 `Q=C·a·sgn(Δh)·√|Δh|`，允许负向过闸（尾水回顶）
- `src/rehearse/swe2d.hpp`：二维笛卡尔浅水求解器（逐维二维 HLLC + minmod +
  SSP-RK2），处理斜入射湿干前缘；近干单元格速度规整防止动量奇异
- `src/rehearse/coupling.hpp`：主槽与二维侧湾的**共享物理过水界面**
  - 同一界面每步只结算一次，体积通量与两个水平方向动量按界面法向同时入账，
    两侧符号相反；不可回排界面在尾水顶托时只截到零
- `src/rehearse/schedule.hpp`：双闸 0D 调度引擎，额定曲线双线性插值（不向表外
  外推），两段独立水量账面，缺测尾水不臆造排出能力，保留负向过闸
- `src/rehearse/constraints.hpp`：保护库容、动作时窗、对时误差、缺测观测、
  联通段义务的联合核验，给出可办/维持/改约/待观测判定与等待区间
- `src/rehearse/io.hpp` / `csv.hpp`：不可信 CSV 的严格解析，缺测字段显式保留
  为未知，绝不以零值顶替尾水水位；非法输入受控报错退出（返回码 2）

## 构建与测试

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 2
ctest --test-dir build --output-on-failure
```

可选 sanitizer 构建（需要正常的 ASan 运行环境）：

```bash
cmake -S . -B build-asan -DREHEARSE_SANITIZE=ON
cmake --build build-asan
```

## 子命令

| 命令 | 用途 |
| --- | --- |
| `rehearse probe <snapshot.csv>` | 资料场快速核查（兼容原 fixture_probe） |
| `rehearse replay1d <case_dir>` | 一维狭槽水动力预演 + 闸门计划/保护线/缺测核验 |
| `rehearse replay0d <two_gate_dir>` | 双闸 0D 调度预演 + 约束/缺测/对时核验 |
| `rehearse front2d <side_bay_dir> <east_first\|north_first>` | 二维斜入射干床水锋与水量/前沿核验 |
| `rehearse verify` | 内置解析基准自检（静水、Stoker 干坝、闭合） |
| `coupling_check <side_bay_dir>` | 侧湾共享界面双向转移与不可回排核验 |
| `order_check` | 三分辨率平滑区收敛阶自检（要求 ≥ 1.8） |

## 关键核验结论的可复现性

- **静水守恒**：`verify` 报告最大动量约 1e-16，水量闭合机器精度
- **Stoker 干坝水锋**：湿润前沿偏差不超过两个细网格单元，闭合 < 0.5%
- **收敛阶**：`order_check` 二维平滑区自收敛阶 ≥ 1.8
- **水量闭合**：按「域内水量 + 净出流 − 净入流 = 初始水量」核算，
  出流前相对残差 < 0.5%；干区不因归一化或边界处理获得水量
- **资源占用**：完整动作报告运行 < 0.3 s，峰值驻留内存约 10 MiB
  （约束为 2 逻辑核、384 MiB、20 s）
- **健壮性**：非法开度、负水深、损坏数值、错误表头、缺文件、全干槽均受控
  处理或干净退出，不产生非有限状态

## 输入数据约定

所有外部记录均按不可信数据处理：

- 尾水空字段表示缺测，插值遇缺测区间返回未知，调度上转为「需补观测」
- 闸门开度必须落在 `[0,1]`，越界即拒绝
- 干单元格不允许携带非零初始流量
- `x` 坐标与采样时刻必须严格单调
