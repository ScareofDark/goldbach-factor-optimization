# 只保留分母恰为 4q 的最简分数

候选推导。沿用[单频交替公式](alternating.md)的记号，取 $H=L^6$，$Q=N/H$。以下结论仍逐个偶数成立，平均用到了整个模数区间。

## 1. 奇分子频率与约分

写 $S(\alpha)=\sum_n f(n)e(n\alpha)$，$e(x)=\exp(2\pi i x)$，$Z(\alpha)=e(-N\alpha/2)S(\alpha)$。奇分子等距网格的平均满足
$$
 \frac1{2q}\sum_{\substack{a\bmod4q\\a\text{ 奇}}} e(am/(4q))
 =\begin{cases}(-1)^{m/(2q)}&2q\mid m,\\0&\text{其余}.\end{cases}
$$
因此 $D_q,T_q$ 分别是 $|Z|^2,\operatorname{Re}(Z^2)$ 在此网格上的平均，$E_q^-$ 是 $(\operatorname{Im}Z)^2$ 的平均。给这三个量加星号表示只取 $(a,4q)=1$ 的项，**分母仍为 $2q$**。等价地，每一项由
$$
 \operatorname{Im}Z(a/(4q))=\sum_{p<N}(\log p)\sin\left(2\pi(p-N/2)a/(4q)\right)
$$
这样的实和给出反对称原始坐标。这里的最简分数与模数的 Dirichlet 本原特征是不同的概念。

任一量 $V=D,T,E^-$ 都有
$$
 V_q=\sum_{d\mid q,\ 2\nmid d} V_{q/d}^*/d,\qquad
 V_q^*=\sum_{d\mid q,\ 2\nmid d}\mu(d)V_{q/d}/d .\tag{6}
$$
第一式按奇分子与分母的最大公因数分组，第二式由 Möbius 反演。特别地 $D_q^*\ge0$，$|T_q^*|\le D_q^*$，$2E_q^{-*}=D_q^*-T_q^*$，其中 $E_q^{-*}$ 表示 $(E_q^-)^*$。

## 2. 控制约分尾部

固定 $B>0$，取 $R=L^{B+12}$，$Y=2Q/R$。在 (6) 第二式对 $q$ 平均，$d>R$ 的贡献绝对值至多
$$
 \ll Q^{-1}\sum_{s\le Y}D_s
 \ll (L/Q)\sum_{t\le Y}D_t^* .
$$
第一步是固定 $s=q/d$ 后求 $Q/s<d\le2Q/s$ 上的调和和。第二步用 (6) 第一式与非负性。

对 $t\le U_0=L^{B+12}$，模 $4t$ 的既约类主项相消，因为 $(a,4t)=1$ 时 Ramanujan 和为 $\mu(4t)=0$。由R. C. Vaughan, *The Bombieri–Vinogradov Theorem*第 2 页，$S(a/(4t))\ll_{B,C} N L^{-C}$，这里先取足够精度吸收 $4t$ 个类及非单位素数。故这一段可忽略。对 $U<t\le 2U$ 的最简分数，分母至多 $8U$，间距至少 $1/(64U^2)$。由[采样证明](../phase-2026-12-17/projection.md)第 2 节同样的积分不等式，
$$
 \sum_{U<t\le2U}D_t^*\ll (N/U+U)NL.
$$
对 $U_0\le U\le Y$ 按倍增区间求和，代回得 $O(N L^2(H/U_0+1/R))=O_B(NL^{-B})$。这里小分母主项消失是控制约分尾的关键，绝对值大筛本身在小分母处不够。

## 3. 平均公式

定义
$$
 c=\sum_{2\nmid d}\frac{\mu(d)}{d^2}=\frac8{\pi^2},\qquad
 B_h^*(H)=\sum_{2\nmid d}\frac{\mu(d)}{d^2}B_h(dH).
$$
在 $d\le R$ 上，$\mathbb E_{Q/d}$ 对应的参数是 $dH$，仍为固定多项对数。套用[式 (3)](alternating.md)时，归一化因子为
$$
 \frac{\#\{s: Q/d<s\le 2Q/d\}}{d\,\#\{q:Q<q\le2Q\}}
 =d^{-2}+O(1/(Qd)).
$$
用 $|B_h(x)|\ll\log^2(2+x)$，因 $|g_h(t)|\le\tau(t)/t$，以及 $G\le D_0\ll NL$，可将主项延至全和，尾部 $\ll N(L+\log^2(2RH))/R$，取整损失也在误差内。故
$$
 \boxed{\mathbb E_Q T_q^*=cG-NB_N^*(H)+O_B(NL^{-B}),\quad
 \mathbb E_Q D_q^*=cD_0-NB_0^*(H)+O_B(NL^{-B}).}\tag{7}
$$
[式 (4)](alternating.md)的证明对每个 $dH\ge H$ 的纯算术求和一致成立。用 $\sum_{d\ {\rm odd}}d^{-2}=\pi^2/8$，
$$
 \left|\frac{B_N^*(H)}{c\mathfrak S}-1\right|
 \le \frac{\pi^4}{64}\big(\exp(e^2-12)+o(1)\big)<.016.
$$
尤其每个充分大偶数上，只需证明
$$
 \boxed{2\mathbb E_Q E_q^{-*}
 \le cD_0-NB_0^*(H)+.98\,c N\mathfrak S.}\tag{8}
$$
由此将有 $G\ge(.004-o(1))N\mathfrak S$。最简分数上的估计 (8) **未证**，常数 .98 是预设预算。原单频问题在约分后变成一个纯正弦平方和的上界问题。平均总能量可算出，但它的虚部平方所占比例仍未受控。
