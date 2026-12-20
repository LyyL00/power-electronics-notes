# 单机构网变流器的暂态同步稳定：功角加速、限流模式切换与“限流死区”

> 本章只回答两件事：故障期间功角为什么会单调跑偏；限流动作之后，“切回电压源”为什么会失败。

## 一页速览

- 问题：GFM（以 VSG 为代表）在电压跌落时电磁功率骤降，转子加速；电流一旦越限，外特性由电压源切为电流源，功角曲线被重塑，切除后可能再也退不出限流。
- 结论一：故障期间是否存在平衡点，只取决于残压系数 $k$ 与临界值 $k_{cr}=P_mX_f/(EU_0)$ 的大小关系；$k<k_{cr}$ 时功角单调漂移，任何控制都只能“撑到切除”。
- 结论二：限流不是简单“削顶”，而是把 $P_e(\delta)$ 变成分段、非正弦、甚至与 $P_m$ 无交点的曲线。等面积定则仍然可用，但加速面积必须用限流后的曲线算。
- 结论三：死区的本质是切除后系统仍落在限流平衡点，且该点所需电流大于 $I_{max}$，即退出集 $|\delta|<\delta_{ex}$ 不包含限流平衡角。
- 工程含义：限流器的退出逻辑不能只看电流幅值，必须与功角位置联合判断。

【事实】指文献或教材已有结论，【推导】指本章可复核的推导，【判断】指作者观点。未标注处为推导或常规结论。

## 0. 本章定位

前置知识：同步机功角稳定与等面积定则、Park 变换、VSG 有功—频率环。
本章把同步机那一套搬到变流器上，但保留两个变流器特有的东西：电流上限，以及限流前后外特性的突变。
下一章把单机推广到多机，耦合项会从单纯的线路阻抗，扩展为“功率—角度”与“无功—电压”双通道。

## 1. 物理图景

先不看公式，按时间顺序走一遍。

1. 故障前：VSG 内电势 $E$ 与电网电压 $U$ 相差 $\delta_0$，输出 $P_m$，电流小于 $I_{max}$。
2. 故障发生：$U$ 跌到 $kU_0$。$P_e$ 正比于 $U$，瞬间下移；转子输入仍是 $P_m$，于是开始加速。
3. 电流越限：变流器触发限流。外特性从“给定电压”变成“给定电流”，幅值钳在 $I_{max}$，$P_e(\delta)$ 的形状被改写。
4. 故障持续：$\delta$ 继续增大，可能越过新的不稳定平衡点，甚至整条曲线都落在 $P_m$ 之下。
5. 故障切除：$U$ 恢复。若此时 $\delta$ 还在退出集内，限流释放，回到电压源；若不在，限流自持，电压恢复失败，这就是限流死区。

第 3 步往往与第 2 步几乎同时发生。以第 4 节参数为例，电压跌到 10% 的瞬间，电流由 0.82 pu 跳到约 1.82 pu，越限不需要等待转子摆开。这提示一个方法论问题：不能先算“无限流”的功角曲线、再补一个限流修正，因为限流从故障第一个周波起就在改写轨迹。

```mermaid
flowchart LR
  A[正常运行 电压源] -->|电压跌落| B[功角加速]
  B -->|电流越限| C[限流模式 电流源]
  C -->|切除且角在退出集内| A
  C -->|切除但角在退出集外| D[限流死区]
  D -->|功率指令重构| A
```

三个时间尺度必须分开：开关周期（几十微秒）、限流与内环（毫秒）、转子摆动（百毫秒到秒）。本章所有“稳定”都指最慢的那个尺度。

## 2. 建模与推导

### 2.1 转子运动方程

VSG 的核心是把同步机的摇摆方程搬进控制器。要算“转速如何被功率不平衡驱动”，写：

$$J\frac{d\omega}{dt}=P_m-P_e-D(\omega-\omega_0) \tag{1}$$

$$\frac{d\delta}{dt}=\omega-\omega_0 \tag{2}$$

符号说明：$J$ 为转动惯量（$\mathrm{kg\cdot m^2}$），$\omega$ 为电角速度（rad/s），$\omega_0$ 为额定电角速度，$\delta$ 为内电势超前电网电压的功角，$P_m$ 为功率指令，$P_e$ 为电磁功率，$D$ 为阻尼系数（$\mathrm{N\cdot m\cdot s/rad}$）。

物理意义：(1) 是转矩平衡，$P_m-P_e$ 是加速转矩，$D$ 项模拟阻尼绕组；(2) 说明功角是转速偏差的积分。两式合起来给出一个关键性质：只要 $P_m>P_e$ 持续存在，$\delta$ 就单调增大，没有自恢复机制。

工程上更常用标幺形式。要消去 $J$，定义惯性常数 $H=J\omega_s^2/(2S_{base})$，写：

$$\frac{2H}{\omega_s}\frac{d^2\delta}{dt^2}=P_m-P_e-\frac{D_{pu}}{\omega_s}\frac{d\delta}{dt} \tag{3}$$

符号说明：$H$ 为惯性常数（s），$S_{base}$ 为容量基准，$D_{pu}$ 为以“标幺功率/标幺转速”计的阻尼，$\omega_s$ 为同步角速度。

物理意义：$H$ 越大，同样的功率不平衡引起的角加速度越小，临界切除时间按 $\sqrt{H}$ 增长。

### 2.2 功率—角度关系及其假设

要算“功角为 $\delta$ 时送出多少有功”，从相量出发。设变流器内电势 $\dot E=E\angle\delta$，电网电压 $\dot U=U\angle0$，两者之间只有电抗 $X$，则

$$\dot I=\frac{E\angle\delta-U\angle0}{jX},\qquad S=3\dot E\dot I^{*}$$

整理得

$$P_e=\frac{3EU}{2X}\sin\delta \tag{4}$$

符号说明：$E$、$U$ 取 dq 坐标系下的幅值（幅值不变 Park 变换），$X$ 为内电势到电网之间的总电抗（变压器、线路与虚拟阻抗之和）。

此处必须交代三个假设，否则 (4) 会被误用：

- 忽略电阻：$R\ll X$，电流与电压差近似正交，有功只由 $\sin\delta$ 决定；$R/X>0.3$ 时 (4) 的误差不可忽略。
- 线路感性：$X=\omega L$，不考虑线路电容；串联补偿度高或以电缆为主的场景要另建模型。
- 相量近似：$E$、$U$、$I$ 均为基波正弦且三相对称，忽略内环带宽、开关次谐波与负序分量；内环带宽低于两倍工频时，$E$ 跟不上 $\delta$ 的变化，(4) 会高估同步转矩。

式 (4) 的 $3/2$ 来自幅值不变 Park 变换下 $P=\frac{3}{2}(u_di_d+u_qi_q)$ 的系数。若 $E$、$U$ 改用相电压有效值，系数变成 3；标幺制下两者都归一为 1，即

$$P_e=\frac{EU}{X}\sin\delta \tag{5}$$

后文一律用标幺值，$E=U_0=1$，$X$ 为标幺电抗。

### 2.3 故障期间：曲线整体下移与单调漂移

要算“残压为 $kU_0$ 时还能送多少功率”，把 (5) 中的 $U_0$ 换成 $kU_0$、$X$ 换成故障期间电抗 $X_f$：

$$P_e^{f}=\frac{E\,kU_0}{X_f}\sin\delta,\qquad k=\frac{U_f}{U_0} \tag{6}$$

物理意义：$k$ 只缩放幅值，不改变正弦形状，整条曲线相对 $P_m$ 整体下移。下移多少由 $k$ 决定，这就是“电压跌落等于同步转矩按比例丢失”。

这里默认了 $P_m$ 在故障期间不变，理由有三条。其一，$P_m$ 来自上层调度或一次调频，其积分时间常数在百毫秒到秒级，而故障持续时间通常小于 0.5 s，调频环节来不及动作。其二，VSG 的功率指令由功率外环给定，不取自电网电压反馈，因此电压跌落不会直接改变它。其三，除非专门配置了低电压穿越降载逻辑，否则控制器没有理由在故障瞬间修改指令。正是“$P_m$ 近似恒定、$P_e$ 整体下移”这一对矛盾，围出了加速面积；反过来，主动下调 $P_m$ 就能直接削减加速面积，这正是许多提升暂态稳定策略的物理本质【判断】。

要判断故障期间还有没有平衡点，令 $P_m=P_e^f$ 有解，得临界残压

$$k_{cr}=\frac{P_mX_f}{EU_0} \tag{7}$$

说明：$k<k_{cr}$ 时 $P_m$ 高于整条 $P_e^f$ 曲线的峰值，方程无解，系统不存在平衡点。

此时功角的行为可直接读出：

$$\frac{d\omega}{dt}=\frac{P_m-P_e^{f}(\delta)}{J}>0,\quad \forall\delta \tag{8}$$

即 **$\delta$ 严格单调增大、角速度单调上升**，直到保护切除或失步。这就是“撑到切除”的数学含义：故障期间没有任何控制能把 $\delta$ 拉回来，只能减小加速度、争取时间。

需要注意，(8) 是充分条件而非必要条件。若 $k>k_{cr}$，故障期间存在平衡点，但若故障瞬间 $\delta$ 已越过不稳定平衡点 $\delta_u^f=\pi-\arcsin(k_{cr}/k)$ 且转速为正，同样会单调漂移。所以“有平衡点”不等于“不会跑飞”。

### 2.4 等面积定则与临界切除角

要算最晚允许切到多晚，用等面积：加速面积等于减速面积。

$$A_{acc}=\int_{\delta_0}^{\delta_c}\left(P_m-P_e^{f}\right)d\delta,\qquad A_{dec}=\int_{\delta_c}^{\delta_u}\left(P_e^{p}-P_m\right)d\delta \tag{9}$$

符号说明：$\delta_0$ 为故障前平衡角，$\delta_c$ 为切除角，$\delta_u=\pi-\arcsin(P_mX_p/(EU_0))$ 为故障后不稳定平衡角，$P_e^{p}$ 为电压恢复后的功角曲线，$X_p$ 为故障后电抗。

把 (6) 代入并令 $A_{acc}=A_{dec}$，整理得闭式解：

$$\cos\delta_{cc}=\frac{K_p\cos\delta_u-K_f\cos\delta_0+P_m(\delta_u-\delta_0)}{K_p-K_f} \tag{10}$$

其中 $K_f=EkU_0/X_f$，$K_p=EU_0/X_p$。

说明：$\delta_{cc}$ 随 $k$ 减小而减小，随 $X_p$ 增大而减小。$K_f\to K_p$ 时（故障前后曲线重合）分母趋零，系统本就没有加速面积，临界角概念退化，这是正常现象。

若限流把故障期间曲线削成“正弦加平顶”（见 3.1 节），(10) 要改成分段积分。设平顶起点 $\delta_1=\arcsin(U_fI_{max}/K_f)$，则隐式方程为

$$
P_m(\delta_1-\delta_0)-K_f(\cos\delta_0-\cos\delta_1)+(P_m-U_fI_{max})(\delta_{cc}-\delta_1)
=K_p(\cos\delta_{cc}-\cos\delta_u)-P_m(\delta_u-\delta_{cc}) \tag{11}
$$

(11) 没有初等闭式解，用二分或牛顿法求根即可，第 4 节给数值结果。

### 2.5 临界切除时间

要算对应于 $\delta_{cc}$ 的时间，把 (3) 乘以 $\dot\delta$ 并积分一次，得能量关系

$$\frac{H}{\omega_s}\left(\frac{d\delta}{dt}\right)^2=A_{acc}(\delta) \tag{12}$$

分离变量后：

$$t_{cr}=\sqrt{\frac{H}{\omega_s}}\int_{\delta_0}^{\delta_{cc}}\frac{d\delta}{\sqrt{A_{acc}(\delta)}} \tag{13}$$

物理意义：$t_{cr}$ 由加速面积沿轨迹累积的快慢决定。$A_{acc}$ 在积分号内开方，所以故障深度对 $t_{cr}$ 的影响是非线性的。工程上可直接数值积分 (13)，不必解微分方程。

## 3. 稳定判据与临界条件

### 3.1 三类限流方案及其对功角曲线的重塑

限流的物理约束很硬：器件热容量只允许 $I_{max}$ 持续 1 至 2 秒，典型值 1.1 至 1.5 pu。三种主流做法对功角曲线的改写方式完全不同，其中“电流参考饱和”与“q 轴优先”两种外特性已有较系统的对比【事实】[1-3]。

| 方案 | 实现 | 限流后外特性 | $P_e(\delta)$ 形状 | 主要风险 |
|---|---|---|---|---|
| d-q 轴优先限流 | 按优先级缩放 $i_d$、$i_q$，或直接对电流幅值饱和 | 电流源，电流角由优先级决定 | 分段、平顶，可能出现负斜率段 | 优先级切换引起转矩突变 |
| 虚拟阻抗 | 越限时投入 $X_v$，$X_{eff}=X+X_v$ | 仍是电压源 | 连续下压的正弦，幅值 $EU_0/(X+X_v)$ | 压降大，$X_v$ 过大导致自失步 |
| 限流参考值切换 | 越限即切到电流环，带回差或延时退出 | 电流源，切换瞬间不连续 | 跳变，可能与 $P_m$ 无交点 | 抖动、退出失败，形成死区 |

对 d-q 优先限流，若 $i_q$ 优先（保无功支撑），则 $i_d=\sqrt{I_{max}^2-i_q^2}$，有功被压成

$$P_e^{cl}=\min\left(K_f\sin\delta,\ U_fI_{max}\right) \tag{14}$$

说明：(14) 是正弦削顶，$\delta<\delta_1$ 段仍随 $\delta$ 上升，之后为常数。常数段与 $P_m$ 无交点，所以限流期间一旦进入平顶，就不存在平衡点。

对虚拟阻抗，若 $X_v$ 随电流自适应增大，则

$$X_{eff}=X+X_v(I),\qquad P_e=\frac{EU_0}{X_{eff}}\sin\delta \tag{15}$$

说明：(15) 保持正弦形状但整体下压。因为 $X_v$ 是电流的连续函数，曲线连续可微，不产生切换面，这是它相对切换式限流的最大优势；代价是正常运行时也带来压降和功角偏移。

对参考值切换，$P_e$ 在切换时刻跳变，向量场不连续。严格分析要用混合系统语言：切换面 $h(x)=I_{max}^2-|I(x)|^2=0$ 把状态空间分成两片，每片有自己的平衡点与吸引域；多 Lyapunov 函数与哈密顿能量函数是两条可用的构造路径[7-8]。

### 3.2 限流死区的数学条件

先定义死区：故障切除、电压恢复后，系统仍收敛到限流平衡点（$|I|=I_{max}$），电压环无法把端电压恢复到参考值。

要判断能不能退出限流，算电压源模式下维持功角 $\delta$ 所需的电流：

$$I_{req}(\delta)=\frac{\left|E\angle\delta-U_0\right|}{X}=\frac{\sqrt{E^2+U_0^2-2EU_0\cos\delta}}{X} \tag{16}$$

退出集就是 $I_{req}\le I_{max}$。取 $E=U_0=1$，解得

$$|\delta|\le\delta_{ex}=\arccos\left(1-\frac{(I_{max}X)^2}{2}\right) \tag{17}$$

这是本章最该记住的判据：**限流能否退出，只取决于功角是否落在 $\pm\delta_{ex}$ 之内**，与电流“看起来降下来了”无关。

若退出逻辑带滞环（回差 $h$），判据要收紧为 $I_{req}\le I_{max}(1-h)$，退出集相应缩小；这就是“加大回差能防抖动、却扩大死区”的定量解释。

死区成立需要下面三条之一：

1. 角度不可行：限流平衡角 $\delta_{cl}$ 满足 $|\delta_{cl}|>\delta_{ex}$。若限流期间电流近似与内电势同相，则 $\delta_{cl}=\arccos\left(P_m/(U_0I_{max})\right)$。此时即使电压已恢复，任何“释放限流”的动作都会立刻因 $I_{req}>I_{max}$ 而重新饱和。
2. 边界滑动：切换面上两侧向量场都指向 $|I|\ge I_{max}$，即 $\nabla h\cdot f^{+}\ge0$ 且 $\nabla h\cdot f^{-}\ge0$。轨迹被粘在约束面上形成滑动模态，永远进不了 $h>0$ 的区域。
3. 积分饱和：限流期间电压环积分器持续累积，切除瞬间内电势指令 $E_{int}$ 已远大于 1，满足 $I_{req}(E_{int},\delta_c)>I_{max}$，一释放就再次越限，形成“释放—饱和”极限环。

三条对应三种修复手段：第一条靠改变功角（功率指令重构），第二条靠改变切换面（滞环或软化），第三条靠抗饱和（条件积分）。只调限流阈值 $I_{max}$ 往往三条都治不了，这是许多工程试错的根源。【判断】

### 3.3 为什么电压恢复会失败

把三条串起来看，机理是闭环的：限流期间 $P_e$ 被压低，$\delta$ 停在比 $\delta_0$ 更大的位置；这个位置对应的电压源电流需求超过 $I_{max}$；于是限流不能退出；限流不退出，$P_e$ 继续由电流源外特性决定，$\delta$ 也就回不到 $\delta_0$。**角度与限流互为因果，形成一个自洽的坏平衡点**。

这也解释了一个反直觉现象：故障切除后母线电压已经恢复，变流器端电压却仍停在 0.7 至 0.8 pu，功率也回不到指令值。测量上看到的是“电压没起来”，根因却在“功角没回去”。

## 4. 算例与数量级

参数全部标幺：$S_{base}=1$ MVA，$U_{base}=690$ V 线电压有效值，$f=50$ Hz，$\omega_s=314.16$ rad/s。

| 参数 | 取值 | 说明 |
|---|---|---|
| $E$ | 1.00 | 内电势 |
| $U_0$ | 1.00 | 电网电压 |
| $X=X_f=X_p$ | 0.50 | 变压器与线路 |
| $P_m$ | 0.80 | 功率指令 |
| $H$ | 3.0 s | 对应 $J=2HS_{base}/\omega_s^2=60.8\ \mathrm{kg\cdot m^2}$ |
| $D_{pu}$ | 2.0 | 阻尼 |
| $I_{max}$ | 1.20 | 限流阈值 |
| $k$ | 0.10 | 残压 10% |

第一步，故障前状态。$\delta_0=\arcsin(P_mX/(EU_0))=\arcsin0.4=23.58^\circ$，$I_0=I_{req}(\delta_0)=0.817<1.2$，未越限。

第二步，故障期间。$K_f=EkU_0/X=0.20<P_m=0.8$，由 (7) 得 $k_{cr}=0.25$，$k=0.10<k_{cr}$，故无平衡点，$\delta$ 单调漂移。限流平顶高度 $U_fI_{max}=0.12$，平顶起点 $\delta_1=\arcsin(0.12/0.20)=36.87^\circ$。

第三步，临界切除角。由 (11) 二分求解得 $\delta_{cc}=93.44^\circ$，此时 $A_{acc}=A_{dec}=0.834$ pu·rad。

第四步，临界切除时间。由 (13) 数值积分得 $t_{cr}=266.6$ ms。若忽略限流、直接用正弦曲线，则 $\delta_{cc}=95.15^\circ$、$t_{cr}=272.6$ ms。本例中限流只让 $t_{cr}$ 缩短约 2%，因为削顶在故障初期反而抬高了 $P_e$。可见“限流必然恶化暂态稳定”并不成立，方向取决于工作点落在曲线的哪一段。

第五步，故障深度灵敏度（同一组参数，仅改 $k$）：

| $k$ | 0.05 | 0.10 | 0.20 | 0.30 | 0.40 |
|---|---|---|---|---|---|
| $\delta_{cc}$/(°) | 91.3 | 93.4 | 98.1 | 103.5 | 110.0 |
| $t_{cr}$/ms | 253 | 267 | 299 | 341 | 403 |

趋势说明：$k$ 越小即故障越深，$\delta_{cc}$ 越小，$t_{cr}$ 也越短；浅故障允许更长的切除时间。0.25 至 0.40 s 的量级偏大，原因是本例 $P_{max}/P_m=2.5$、$H=3$ s 都偏“强”。把 $X$ 增至 0.7 时 $t_{cr}$ 降到 212 ms，落在工程上常见的百毫秒量级【判断】。

第六步，死区校验。由 (17)，$I_{max}X=0.6$，$\delta_{ex}=\arccos(1-0.18)=34.9^\circ$。若切除后系统停在限流平衡角 $\delta_{cl}=\arccos(0.8/1.2)=48.2^\circ$，则 $I_{req}(48.2^\circ)=1.63>1.2$，落在退出集之外，满足死区条件 1。此时即使 $U_0$ 已恢复到 1.0，限流也无法释放。

这个算例的教训是：$\delta_{cc}=93^\circ$ 只说明切除时不会立即失步，并不说明切除后能恢复。两个判据必须分开算。

## 5. 常见误区与适用边界

误区一：把限流后的变流器当成理想电流源。
错在忽略电流角仍受电压环与无功环支配。理想电流源下 $P_e=U_fI_{max}\cos\varphi$ 与 $\delta$ 无关，功角方程退化为恒加速；实际 $i_q$ 随电压误差变化，$P_e(\delta)$ 仍有斜率，甚至可能存在稳定平衡点。正确做法是按具体限流器的 $i_d$、$i_q$ 分配写出分段表达式。

误区二：忽略模式切换的离散性，用一条光滑曲线算临界切除时间。
错在把切换面当成不存在。切换时刻的 $(\delta,\omega)$ 决定轨迹落入哪片吸引域，同样的 $\delta_c$ 配不同的 $\omega_c$ 结果可能相反。正确做法是用混合系统或多 Lyapunov 函数，或至少做带事件检测的时域仿真。

误区三：用故障前参数算故障后稳定。
错在 $X_p\ne X_0$（切除线路后阻抗变大）、$E$ 参考可能被限幅、$P_m$ 可能已被降载。任一变化都会显著改变 $\delta_u$ 与 $\delta_{cc}$。正确做法是故障后网络重新等值，并核对限流期间的功率指令。

误区四：把 PLL 的小信号结论套到 GFM。
错在 GFM 没有 PLL，同步由功率环完成；失稳是大范围能量问题，$\delta$ 可跨越 90°，线性化的阻尼比与带宽没有意义。PLL 的“短路比越低越容易失稳”也不能直接搬用，GFM 在弱网下反而常常更稳，除非限流介入。

误区五：把电压恢复等同于限流退出。
两者判据不同：电压恢复看端电压幅值，限流退出看 $I_{req}(\delta)\le I_{max}$。端电压可以恢复到 0.95 pu 而限流仍自持，因为电流角不对。正确做法是同时监视 $|I|$ 与 $\delta$，用 (17) 做联合判据。

适用边界：本章假设三相对称、$R\ll X$、内环远快于转子摆动、限流器瞬时动作。不对称故障、极低短路比（$X>1$）、内环带宽接近工频时，(5) 与 (11) 都需修正。

## 6. 可写论文的切入点

| 方向 | 修补的缺口 | 需要的新公式 | 适合的期刊栏目 |
|---|---|---|---|
| 把限流死区纳入临界切除时间判据 | 等面积定则默认切除即回电压源，未考虑退出失败 | 带切换面的 CCT 映射 $T_{crit}(\delta_c,\omega_c;I_{max})$ 与退出可达域 $\mathcal{R}_{exit}$ 的解析边界 | 《电网技术》“新能源并网与稳定分析” |
| 三类限流器 $P_e(\delta)$ 重塑的统一解析刻画 | 现有工作各算各的曲线，无法横向比较 | 统一形式 $P_e=\mathcal{F}(\delta;I_{max},\varphi(i_d,i_q))$ 的分段闭式，以及无交点的充要条件 | 《中国电机工程学报》“电力电子装备与系统” |
| 限流死区的主动退出与电压恢复策略 | 现有策略靠延时与滞环，缺乏可达性保证 | 最小能量恢复轨迹与退出时刻的最优控制解 | 《电力系统自动化》“控制与保护” |

## 7. 自测题

题 1：$k<k_{cr}$ 时功角为什么单调？若 $k>k_{cr}$，是否一定不单调？

<details>
<summary>答案</summary>

$k<k_{cr}$ 时 $P_m$ 高于 $P_e^f$ 的峰值，对任意 $\delta$ 都有 $P_m-P_e^f>0$，由 (1) 得 $d\omega/dt>0$，故 $\delta$ 严格递增。$k>k_{cr}$ 只保证存在平衡点；若初始 $\delta$ 已越过 $\delta_u^f$ 且 $\omega>\omega_0$，仍会单调漂移。
</details>

题 2：从 (9) 推出 (10)，并说明 $K_f=K_p$ 时为何退化。

<details>
<summary>答案</summary>

展开 $A_{acc}=P_m(\delta_c-\delta_0)-K_f(\cos\delta_0-\cos\delta_c)$ 与 $A_{dec}=K_p(\cos\delta_c-\cos\delta_u)-P_m(\delta_u-\delta_c)$，令两者相等，消去 $P_m\delta_c$ 后整理即得 (10)。$K_f=K_p$ 时分母为零，物理上故障前后曲线重合、没有加速面积，任何切除角都稳定，临界角概念失效。
</details>

题 3：三类限流方案中哪一种保持电压源外特性？它对 $P_e(\delta)$ 是“平移”还是“缩放”？

<details>
<summary>答案</summary>

虚拟阻抗。它不切换控制模式，只把等效电抗从 $X$ 增到 $X+X_v$，因此 $P_e$ 仍是正弦，幅值按 $X/(X+X_v)$ 缩放，属于整体下压而非平移；曲线连续可微，不产生切换面。
</details>

题 4：$X=0.5$、$I_{max}=1.2$、$P_m=0.8$、$U_0=1$，判断是否存在死区。

<details>
<summary>答案</summary>

$\delta_{ex}=\arccos(1-0.6^2/2)=34.9^\circ$，$\delta_{cl}=\arccos(0.8/1.2)=48.2^\circ>34.9^\circ$，且 $I_{req}(48.2^\circ)=1.63>1.2$，满足死区条件 1，存在死区。
</details>

题 5：为什么 PLL 的阻尼比与带宽判据不能用于 GFM 的暂态同步稳定？

<details>
<summary>答案</summary>

PLL 判据来自平衡点附近的线性化，描述小扰动下的振荡衰减；GFM 的暂态失稳是 $\delta$ 跨越数十度、$P_e$ 强非线性的能量问题，平衡点可能根本不存在（$k<k_{cr}$），线性化无定义。两者数学对象不同：一个是特征值，一个是吸引域或能量函数。
</details>

## 8. 参考文献

1. K. G. Saffar, S. Driss, F. B. Ajaei. Impacts of Current Limiting on the Transient Stability of the Virtual Synchronous Generator. IEEE Transactions on Power Electronics, 2023, 38(2): 1509–1521. [10.1109/TPEL.2022.3208800](https://doi.org/10.1109/TPEL.2022.3208800)
2. E. Rokrok, T. Qoria, A. Bruyere, B. Francois, X. Guillaud. Transient Stability Assessment and Enhancement of Grid-Forming Converters Embedding Current Reference Saturation as Current Limiting Strategy. IEEE Transactions on Power Systems, 2022, 37(2): 1519–1531. [10.1109/TPWRS.2021.3107959](https://doi.org/10.1109/TPWRS.2021.3107959)
3. S. P. Me, M. H. Ravanji, B. Leonardi, D. Ramasubramanian, J. Ma, S. Zabihi, B. Bahrani. Transient Stability Analysis of Virtual Synchronous Generator Equipped With Quadrature-Prioritized Current Limiter. IEEE Transactions on Power Electronics, 2023, 38(9): 10547–10553. [10.1109/TPEL.2023.3278835](https://doi.org/10.1109/TPEL.2023.3278835)
4. X. Zhao, D. Flynn. Grid-Forming Converter Current Limiting Design to Enhance Transient Stability for Grid Phase Jump Events. IFAC-PapersOnLine, 2022, 55(9): 140–145. [10.1016/j.ifacol.2022.07.025](https://doi.org/10.1016/j.ifacol.2022.07.025)
5. X. Zhao, D. Flynn. Grid-Forming Converter Angular Speed Freezing to Enhance Transient Stability in 100% Grid-Forming and Mixed Power Systems. IFAC-PapersOnLine, 2022, 55(9): 425–430. [10.1016/j.ifacol.2022.07.074](https://doi.org/10.1016/j.ifacol.2022.07.074)
6. X. Li, R. Zhu. Transient Stability Analysis of Grid-Forming Converter Embedding Adaptive Virtual Impedance as Current Limiting Strategy. 2024 2nd Power Electronics and Power System Conference (PEPSC), 2024: 95–100. [10.1109/PEPSc63375.2024.10823469](https://doi.org/10.1109/PEPSc63375.2024.10823469)
7. Y. Li, J. Liu, Y. Liu, S. Yang, Z. Du. Transient stability analysis of virtual synchronous generator with current saturation by multiple Lyapunov functions method. IET Generation, Transmission & Distribution, 2024, 18(5): 1014–1025. [10.1049/gtd2.13114](https://doi.org/10.1049/gtd2.13114)
8. Y. Fan, M. Han, S. Wang, L. Zhang, W. Xie. Transient Stability Analysis of Grid-Forming Converter in Current Limiting Mode Based on Hamiltonian Theory. IEEE Transactions on Power Delivery, 2025, 40(4): 1836–1846. [10.1109/TPWRD.2024.3461725](https://doi.org/10.1109/TPWRD.2024.3461725)
9. Z. Zhang, C. Lehmal, P. Hackl, R. Schuerhuber. Transient Stability Analysis and Post-Fault Restart Strategy for Current-Limited Grid-Forming Converter. Energies, 2022, 15(10): 3552. [10.3390/en15103552](https://doi.org/10.3390/en15103552)
10. N. Baeckeland, B. Yang, G.-S. Seo. Transient Stability-Enhancing Method for Grid-Forming Inverters Under Current Limiting. IEEE Transactions on Power Electronics, 2025, 40(5): 6714–6725. [10.1109/TPEL.2025.3532490](https://doi.org/10.1109/TPEL.2025.3532490)

### 待核实线索

- 马庭豪等，《电网技术》2026 年第 4 期，用功率与角频率偏差反馈补偿抑制故障期间功角与频率波动。在线数据库未检索到该条目，作者、卷期、页码均未核实，不作为本文论据。
- “切除后 220 ms 退出限流、289 ms 恢复电压”的说法来自二手转述，未找到原始出处。
- DOI 10.17775/cseejpes.2024.08620（Enhanced Transient Stability Strategy for Grid-Forming Converter Based on Current Limiting，CSEE JPES 2025）：DOI 可解析，标题与期刊已核实；但 Crossref、OpenAlex、Semantic Scholar 均未返回作者与卷期页码，故不进入正文引用编号。
