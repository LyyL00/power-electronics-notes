# 单机跟网变流器（GFL）的暂态同步稳定：PLL 摆方程、平衡点存在性与临界切除角

> 跟网变流器没有转子，但它会“失步”。这一章把失步还原成一个二阶非线性摆，并说清电流限幅如何把摆的支点抽走。

## 一页速览

- 跟网变流器的同步完全依赖锁相环（PLL）；把 PLL 的 PI 参数写成阻尼比与自然频率后，其大信号动态就是一个**带非线性阻尼的摆**：$\ddot\gamma+k_pU\cos\gamma\,\dot\gamma+k_iU\sin\gamma=0$。
- 阻尼项含 $\cos\gamma$：$\gamma<90^\circ$ 时为正阻尼，越过 $90^\circ$ 后变为**负阻尼**，PLL 会自己加速甩出去。这是“失步”的数学本质。
- 能量分界线给出临界角速度 $\dot\gamma_c=2\sqrt{k_iU}$；PLL 带宽 50 Hz 时约 628 rad/s，与文献中“PLL 频率大幅摆动”的描述在量级上一致。
- 故障期间若电流限幅，功率上限被钉在 $1.5UI_{\max}$；**平衡点存在条件**是 $P_m\le 1.5UI_{\max}$，即电网电压低于 $U_{cr}=P_m/(1.5I_{\max})$ 时，系统从一开始就无解，只能撑到切除。
- 用等面积法算临界切除角时，应把“失稳边界”设在内电势角 $90^\circ$，而不是经典的 $180^\circ-\delta_0$，否则会得到明显偏乐观的 $t_{cr}$。

## 0. 本章定位

本章只需要前置知识：功角概念、二阶系统阻尼比、以及“功率—角度曲线”的读图能力。
读完后应能独立回答三个问题：PLL 为什么会甩出去、故障多深就没有平衡点、切除时间最多能有多长。
下一章（02）把“电压源 + 限流”的构网情形接上；本章的摆方程和等面积思路会在那里复用，但失稳机理不同，不要直接套。

## 1. 物理图景

跟网变流器自身不产生电压相角，它靠 PLL 测量电网电压的相位，再把电流“对准”这个相位注入。于是存在两个角：

- 电网电压的相位 $\theta_g$；
- PLL 估计的相位 $\theta_p$。

正常时二者重合。故障发生时，电网电压跌落、相位跳变，PLL 的测量输入（q 轴电压 $u_q$）不再是一个干净的直流量，PI 调节器会推动 $\theta_p$ 去追 $\theta_g$。如果追的过程里 $\theta_p$ 冲过了头、越过了 $90^\circ$，PLL 的反馈极性反转，它会越追越远——这就是**暂态同步失稳**，也叫 PLL 失锁。

```mermaid
flowchart LR
  A[电网故障<br/>电压跌落或相位跳变] --> B[u_q 出现大偏差]
  B --> C[PLL 比例积分输出频率偏差]
  C --> D[PLL 角快速追电网角]
  D --> E{角误差是否超过 90 度}
  E -- 否 --> F[阻尼为正<br/>振荡收敛]
  E -- 是 --> G[阻尼变负<br/>角误差发散]
  G --> H[电流相位错乱<br/>保护动作]
```

注意：这里的“角度”是 PLL 估计角与真实电网角之差，不是同步机的转子角。二者数学形式相似，物理来源完全不同——这是本章最容易混淆的地方。

## 2. 建模与推导

### 2.1 符号与假设

| 符号 | 含义 | 典型值（标幺） |
|---|---|---|
| $U$ | 电网电压幅值 | 1.0，故障时可跌到 0.2 |
| $\theta_g,\theta_p$ | 电网角、PLL 角 | — |
| $\gamma=\theta_p-\theta_g$ | PLL 角误差 | rad |
| $k_p,k_i$ | PLL 比例、积分增益 | 由带宽与阻尼比定 |
| $\omega_0$ | 额定角频率 | $2\pi\times50$ rad/s |
| $I_{\max}$ | 变流器电流上限 | 1.1–1.2 |
| $X$ | 并网电抗 | $1/\mathrm{SCR}$ |
| $E$ | 变流器内电势幅值 | ≈1.0 |
| $H$ | 等效惯性常数 | 2–6 s（GFL 为等效量） |

**假设 A1**：三相平衡，忽略负序与谐波。
**假设 A2**：电流内环带宽远高于 PLL 带宽，分析 PLL 时可把电流环视为理想受控电流源。
**假设 A3**：线路电阻忽略，$X\gg R$。
**假设 A4**：故障期间电网频率恒定，$\dot\theta_g=\omega_0$。

> 这四条假设决定了本章结论的适用范围。违反 A2（弱电网、低开关频率）时，必须引入电流环动态，见文献 [2]。

### 2.2 PLL 的二阶摆方程

标准 SRF-PLL 的 PI 调节器输出角频率：

$$
\dot\theta_p=\omega_0+k_pu_q+k_i x,\qquad \dot x=u_q \tag{1}
$$

其中 $u_q$ 是电网电压在 PLL 同步旋转坐标系下的 q 轴分量。由坐标变换：

$$
u_q=U\sin(\theta_g-\theta_p)=-U\sin\gamma \tag{2}
$$

对 (1) 求导并代入 (2)：

$$
\ddot\gamma+k_pU\cos\gamma\,\dot\gamma+k_iU\sin\gamma=0 \tag{3}
$$

**这就是 GFL 暂态同步稳定的核心方程。** 它与单摆方程同构，但阻尼不是常数，而是 $k_pU\cos\gamma$。

**物理意义**：

- $\gamma=0$ 是稳定平衡点（PLL 对准电网）。
- $\gamma=\pm90^\circ$ 时阻尼为零；$|\gamma|>90^\circ$ 时阻尼为负，任何微小扰动都被放大。
- 所以 GFL 的“稳定域”天然被限制在 $|\gamma|<90^\circ$ 内。这一点与同步机不同：同步机可以运行到接近 $90^\circ$ 的功角，但不会因为阻尼变负而自激。

把增益写成标准二阶形式 $k_p=2\zeta\omega_n$、$k_i=\omega_n^2$（$\omega_n$ 为 PLL 自然角频率，$\zeta$ 为阻尼比），(3) 变为：

$$
\ddot\gamma+2\zeta\omega_nU\cos\gamma\,\dot\gamma+\omega_n^2U\sin\gamma=0 \tag{4}
$$

### 2.3 能量函数与临界角速度

用 $\dot\gamma$ 乘 (3) 并积分，得到能量函数：

$$
E(\gamma,\dot\gamma)=\tfrac12\dot\gamma^2+k_iU(1-\cos\gamma) \tag{5}
$$

$$
\frac{dE}{dt}=-k_pU\cos\gamma\,\dot\gamma^2 \tag{6}
$$

当 $|\gamma|<90^\circ$ 时 $dE/dt\le0$，能量单调衰减，系统收敛；越过 $90^\circ$ 后能量反而增长，系统发散。

穿过不稳定平衡点 $(\gamma=\pi,\dot\gamma=0)$ 的分界线能量为：

$$
E_{sep}=2k_iU \tag{7}
$$

若扰动结束时 $\gamma\approx0$、角速度为 $\dot\gamma_0$，则由 $\tfrac12\dot\gamma_0^2=E_{sep}$ 得：

$$
\dot\gamma_c=2\sqrt{k_iU}=2\omega_n\sqrt{U} \tag{8}
$$

**量级检查**：取 PLL 带宽 50 Hz（$\omega_n\approx314$ rad/s）、$U=1$，得 $\dot\gamma_c\approx628$ rad/s，即约 100 Hz。这与文献中“PLL 频率大幅摆动”的描述在量级上一致；读文献时注意它说的是 rad/s、Hz 还是瞬时频率偏差。

**这说明**：PLL 带宽越高，临界角速度越大，看似“更稳”；但高带宽同时让 PLL 更快地把电流环的畸变引入，弱电网下反而更容易失稳。带宽不是越大越好。

### 2.4 电流限幅：把功率上限钉死

设电流内环理想、功率因数接近 1（PLL 坐标系下 $i_d=I$、$i_q\approx0$），则注入有功为：

$$
P=1.5\,UI\cos\gamma \tag{9}
$$

正常运行时 $I$ 由外环决定；故障时若 $U$ 跌落，为维持 $P_m$，$I$ 必须增大，直到撞上 $I_{\max}$。此时：

$$
P_{\max}^{fault}=1.5\,UI_{\max}\cos\gamma\le1.5\,UI_{\max} \tag{10}
$$

**平衡点存在条件**（令 $P=P_m$）：

$$
P_m\le1.5\,UI_{\max}\quad\Longleftrightarrow\quad U\ge U_{cr}=\frac{P_m}{1.5I_{\max}} \tag{11}
$$

取 $P_m=1$、$I_{\max}=1.2$，得 $U_{cr}=0.556$。也就是说，**故障后机端电压低于 0.556 pu 时，故障期间根本不存在稳定平衡点**，PLL 的“追”从一开始就没有目标，只能靠故障尽快切除。

> 【判断】实际工程中 $U_{cr}$ 会比 0.556 更高：无功电流会占掉一部分 $I_{\max}$，功率因数不为 1，且 $u_q$ 的畸变会让 PLL 提前失锁。式 (11) 是**乐观下界**。

### 2.5 静态功率极限：SCR 的硬约束

即使不限流，GFL 作为电流源也有一个静态功率极限。设变流器端电压为 $U_p$、并网电抗 $X$、电流与端电压同相（$i_q=0$），由相量关系：

$$
U_p=U\cos\gamma,\qquad XI=U\sin\gamma \tag{12}
$$

$$
P=1.5U_pI=1.5I\sqrt{U^2-X^2I^2} \tag{13}
$$

对 $I$ 求极值，得 $I=U/(\sqrt2X)$ 时：

$$
P_{\max}=\frac{0.75\,U^2}{X} \tag{14}
$$

取 $U=1$、$P_m=1$，要求 $P_{\max}\ge P_m$，即 $X\le0.75$，换成短路比：

$$
\mathrm{SCR}=\frac1X\ge\frac{1}{0.75}\approx1.33 \tag{15}
$$

【推导】这是**静态**下界：SCR 低于 1.33 时，无论控制多快都无法送出 1 pu 有功。实际动态失稳阈值更高（文献中常引用 1.5–2.0 的区间），因为还要扣除 PLL 动态、电流环延迟与无功占用的裕度。原始需求中“SCR 低于 1.90 限流被激活”的说法属于**待核实线索**（见第 8 节），但式 (15) 给出了它为什么落在 1–2 之间的物理解释。

### 2.6 等面积法与临界切除角

把 GFL 降阶成“内电势 $E$ 经 $X$ 接入电网”的模型（电流环远快于 PLL 时成立），功率—角度关系为：

$$
P_e(\delta)=\frac{1.5\,UE}{X}\sin\delta \tag{16}
$$

故障前稳态角：

$$
\delta_0=\arcsin\frac{P_mX}{1.5\,UE} \tag{17}
$$

设故障为机端三相短路，$P_f\approx0$。故障期间（等效）转子加速：

$$
A_{acc}=\int_{\delta_0}^{\delta_c}P_m\,d\delta=P_m(\delta_c-\delta_0) \tag{18}
$$

切除后减速面积（边界取 $\delta=90^\circ$，理由见 2.2 节）：

$$
A_{dec}=\int_{\delta_c}^{\pi/2}\left(\frac{1.5UE}{X}\sin\delta-P_m\right)d\delta
=\frac{1.5UE}{X}\cos\delta_c-P_m\left(\frac{\pi}{2}-\delta_c\right) \tag{19}
$$

令 $A_{acc}=A_{dec}$，解出临界切除角 $\delta_{cc}$：

$$
P_m(\delta_{cc}-\delta_0)=\frac{1.5UE}{X}\cos\delta_{cc}-P_m\left(\frac{\pi}{2}-\delta_{cc}\right) \tag{20}
$$

式 (20) 是超越方程，用二分法或牛顿法数值求解（代码见第 4 节）。

临界切除时间由等加速运动估算：

$$
t_{cr}=\sqrt{\frac{4H(\delta_{cc}-\delta_0)}{\omega_0P_m}} \tag{21}
$$

> 【判断】GFL 没有物理转子，这里的 $H$ 是把 PLL 动态折算成摇摆方程后的**等效惯性**，只用于量级估计。严格算 $t_{cr}$ 应对方程 (3) 做数值积分或直接仿真；用 (21) 时务必说明这是等效模型。

## 3. 稳定判据与临界条件

| 判据 | 条件 | 用途 |
|---|---|---|
| 存在性判据 | $U\ge P_m/(1.5I_{\max})$ | 故障期间是否还有平衡点；不满足则只能尽快切除 |
| 静态功率判据 | $\mathrm{SCR}\ge1.33$（$U=1,P_m=1$） | 规划阶段筛掉过弱电网 |
| 动态判据 | $\delta(t_{clear})\le\delta_{cc}$ 且 $\dot\delta\le\dot\gamma_c$ | 校验保护切除时间是否足够快 |

三条判据是**递进**关系：存在性不满足，后两条无意义；静态不满足，动态一定不满足；动态判据才是真正的切除时间校验。

## 4. 算例与数量级

**参数**：$U=E=1.0$、$P_m=1.0$、$H=4$ s、$f_0=50$ Hz、机端三相短路（$P_f=0$）、失稳边界取 $90^\circ$。

| SCR | $X=1/\mathrm{SCR}$ | $\delta_0$ | $\delta_{cc}$ | $t_{cr}$ |
|---|---|---|---|---|
| 5.0 | 0.200 | 7.7° | 79.0° | 252 ms |
| 3.0 | 0.333 | 12.8° | 72.6° | 230 ms |
| 2.0 | 0.500 | 19.5° | 65.8° | 203 ms |
| 1.5 | 0.667 | 26.4° | 60.4° | 174 ms |
| 1.2 | 0.833 | 33.7° | 56.9° | 144 ms |

**读表**：

- SCR 从 3.0 降到 1.2，$\delta_{cc}$ 从 72.6° 降到 56.9°，$t_{cr}$ 从 230 ms 降到 144 ms——**弱电网把允许的切除时间压缩了近 40%**。
- $\delta_0$ 随 SCR 降低而增大，这是裕度变小的直接原因：稳态工作点已经离 $90^\circ$ 更近。
- 若按经典同步机的 $\delta_{\max}=180^\circ-\delta_0$ 计算，同一组参数会得到明显更长的 $t_{cr}$，偏乐观。**这是本章最值得记住的修正。**

复算代码（Python，可直接运行）：

```python
import math
U=E=Pm=1.0; H=4.0; w0=2*math.pi*50
for SCR in [5,3,2,1.5,1.2]:
    X=1/SCR
    d0=math.asin(Pm*X/(1.5*U*E))
    K=1.5*U*E/X
    f=lambda dc: Pm*(dc-d0)-(K*math.cos(dc)-Pm*(math.pi/2-dc))
    lo,hi=d0,math.pi/2
    for _ in range(100):
        m=(lo+hi)/2
        if f(lo)*f(m)<=0: hi=m
        else: lo=m
    dc=(lo+hi)/2
    print(SCR, round(math.degrees(d0),1), round(math.degrees(dc),1),
          round(math.sqrt(4*H*(dc-d0)/(w0*Pm))*1000))
```

## 5. 常见误区与适用边界

1. **把 PLL 的小信号带宽当成大信号稳定裕度。**
   错在：小信号看特征值，大信号看吸引域；带宽高只说明平衡点附近收敛快，不说明角误差能承受多大冲击。
   正确做法：小信号用 $\zeta,\omega_n$，大信号用式 (5) 的能量或数值积分。

2. **故障期间仍用 $P_e=\frac{1.5UE}{X}\sin\delta$ 计算加速面积。**
   错在：电流一旦饱和，$P_e$ 被钉在 $1.5UI_{\max}\cos\gamma$，不再随 $\delta$ 按正弦上升，加速面积会被算错。
   正确做法：先判断电流是否饱和，再分段积分。

3. **忽略阻尼项在 $90^\circ$ 变号。**
   错在：把稳定边界取到 $180^\circ-\delta_0$，得到偏乐观的 $t_{cr}$。
   正确做法：GFL 的实用边界取 $90^\circ$，并在论文中说明理由。

4. **用直流母线电容的能量折算 $H$。**
   错在：GFL 的“惯性”来自 PLL 积分器与外环，不是直流电容；二者时间尺度差一个数量级。
   正确做法：$H$ 只作等效记号，或直接用 PLL 参数 $\omega_n$ 表述。

5. **把同步机的等面积定则原样搬到 GFL 多机系统。**
   错在：多机时 $P_e$ 依赖所有机组的角，加速/减速面积不可简单相加。
   正确做法：见 04 章的临界机群等效或数值积分法。

**适用边界**：本章模型假设电流环理想、电网频率恒定、三相平衡。若 PLL 带宽接近电流环带宽（弱电网、低开关频率），或故障含大量负序，必须用文献 [2] 的耦合模型或电磁暂态仿真。

## 6. 可写论文的切入点

| 方向 | 修补的缺口 | 需要的新公式 | 适合的栏目 |
|---|---|---|---|
| 把限流后的分段 $P_e(\delta)$ 纳入等面积 | 现有等面积假设 $P_f=0$ 或理想正弦，忽略限流平台 | 分段功率函数 + 分段积分边界 | 机理分析 |
| 用能量函数给出 GFL 的吸引域估计 | 多数工作只给仿真曲线，缺解析边界 | Lyapunov/能量函数 + 保守性比较 | 稳定分析 |
| 弱电网下 PLL 与电流环联合降阶 | 单独分析 PLL 或单独分析电流环都不准 | 双时间尺度降阶 + 误差界 | 建模方法 |

## 7. 自测题

**Q1** 为什么 PLL 的阻尼项在 $\gamma=90^\circ$ 处变号？用式 (2) 解释。

**Q2** $U=0.4$、$I_{\max}=1.2$、$P_m=1$ 时，故障期间还有平衡点吗？

**Q3** SCR 从 3 降到 1.2，$t_{cr}$ 下降的主要原因是什么？给出两个。

**Q4** 若把失稳边界从 $90^\circ$ 改回 $180^\circ-\delta_0$，$\delta_{cc}$ 会变大还是变小？为什么这不合理？

**Q5** 式 (8) 中 $\dot\gamma_c\propto\sqrt{U}$，是否说明电压越低越容易稳住？错在哪？

<details>
<summary>答案</summary>

**A1** $u_q=-U\sin\gamma$，对 $\gamma$ 求导得 $-U\cos\gamma$；该项进入阻尼系数，$\gamma=90^\circ$ 时 $\cos\gamma=0$，超过后变负，反馈极性反转。

**A2** 没有。$1.5UI_{\max}=1.5\times0.4\times1.2=0.72<1$，不满足式 (11)。

**A3** 一是 $\delta_0$ 增大（稳态点更靠近边界），二是 $P_e$ 曲线的峰值 $1.5UE/X$ 随 $X$ 增大而下降，减速面积变小。

**A4** 变大。把边界推到 $180^\circ$ 等于假设变流器在 $\gamma>90^\circ$ 仍能提供正阻尼和可控功率，而实际 PLL 在此区间已负阻尼发散，所以该结果不可实现。

**A5** 错。$\dot\gamma_c$ 是允许的初始角速度，它随 $U$ 降低而减小（$\sqrt U$）：电压越低，允许的冲击越小，更容易失稳。
</details>

## 8. 参考文献

1. X. Wang, M. G. Taul, H. Wu, et al. Grid-Synchronization Stability of Converter-Based Resources—An Overview. IEEE Open Journal of Industry Applications, 2020, 1: 115–134. [10.1109/OJIA.2020.3020392](https://doi.org/10.1109/OJIA.2020.3020392)
2. H. Wu, et al. Transient Synchronization Stability Analysis of Grid-Following Converter Considering the Coupling Effect of Current Loop and Phase Locked Loop. IEEE Transactions on Energy Conversion, 2024. [10.1109/TEC.2023.3314095](https://doi.org/10.1109/TEC.2023.3314095)
3. Y. Lu, et al. Robust Stability of Grid-Connected Voltage Source Converter with Phase-Locked Loop. IEEE Transactions on Power Systems, 2023. [10.1109/TPWRS.2023.3273453](https://doi.org/10.1109/TPWRS.2023.3273453)
4. Y. Chen, et al. Transient Synchronous Stability Analysis of Grid-Following Converter Considering Outer-Loop Control with Current Limiting. Electronics, 2024, 13(16): 3337. [10.3390/electronics13163337](https://doi.org/10.3390/electronics13163337)
5. Q. Zhang, et al. Stability Control of Grid-Connected Converter Considering Phase-Locked Loop Frequency Coupling Effect. Energies, 2024, 17(14): 3438. [10.3390/en17143438](https://doi.org/10.3390/en17143438)
6. T. Duong, et al. Transient Stability of Grid-Following Inverters With Frequency Limiters: Region of Attraction and Critical Clearing Time Estimation. IEEE Transactions on Power Electronics, 2026. [10.1109/TPEL.2026.3684888](https://doi.org/10.1109/TPEL.2026.3684888)
7. Y. Yan, et al. Transient Stability Comparison of Grid-Forming and Grid-Following Inverter-Based Resources. 2024 IEEE Texas Power and Energy Conference (TPEC), 2024. [10.1109/TPEC60005.2024.10472263](https://doi.org/10.1109/TPEC60005.2024.10472263)

### 待核实线索

- “SCR 降至 1.90 以下电流限幅被激活”出自原始需求的二手转述，未找到可核实原文；本章式 (15) 只给出 1.33 的静态下界，不能替代该结论。
- 原始需求提到某 IEEE 综述给出上述 1.90 阈值；检索到的综述 [1] 讨论同步稳定框架，未确认其包含该具体数值。引用前请回原文核对。
