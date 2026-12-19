# 挑选行能改变多少反射相关

候选推导，待独立审查。目标 $N$ 始终固定。沿用[两层坐标](lift.md)及[筛后行](sieved.md)的符号。下面的估计允许看完所有数据再挑行、挑辅助素数。它说明行的选择能过滤短关系，但中心化相关在各行的总质量仍由同一个未知数控制。

## 1. 先做一次与模数无关的中心化

令 $S=\sum_n I(n)$，$M=\sum_n g(n)$，假定 $S>0$。在所有 $1\le n<N$ 上定义
$$
 \mu=M/S,\qquad u(n)=g(n)-\mu I(n),\qquad
 C(n)=u(n)u(N-n),\qquad T=\sum_n C(n).
$$
由支集反射不变和 $\sum u=0$，
$$
 T=G_I-M^2/S,\qquad G_I=\sum_n g(n)g(N-n).
$$
每个 $\ell$ 记 $U_a,C_a$ 为 $u,C$ 在 $a\bmod\ell$ 上的和。则[筛后行第 5 节](sieved.md)的逐行相关满足
$$
 \boxed{B_a=C_a-U_a U_b/S_a.}\tag{10}
$$
确实每行从 $u$ 再减 $I U_a/S_a$ 就得到 $h$，展开并用 $S_b=S_a$ 即可。空行的商约定为零。$u,C$ 可以在挑选 $\ell$ 之前确定，这是能对相关本身做大筛的原因。此步对实权、任意反射不变支集都成立。

## 2. 采样不等式和有限误差

任取支于 $1,\ldots,N-1$ 的复向量 $v$，记 $v_a$ 为行和，$v_*=\sum v$。有
$$
 \sum_{\ell\in\mathcal P}\ell\sum_a |v_a-v_*/\ell|^2
 \le 8N\sum_n|v(n)|^2.\tag{11}
$$
由有限正交性，左侧为 $\sum_{\ell}\sum_{j=1}^{\ell-1}|F(j/\ell)|^2$，其中
$F(t)=\sum_n v(n)e((n-N/2)t)$。不同分数在圆上的间距至少 $\delta=1/(4N)$，因为分母为不同素数或同一素数，且均不超过 $2\sqrt N$。用各采样点 $t_0$ 为中心取长度 $\delta$ 的弧 $J$，内点不重叠。对 $H=|F|^2$，
$$
 H(t_0)\le \delta^{-1}\int_J H+\tfrac12\int_J|H'|.
$$
把 $H(t_0)-H(t)$ 写成导数积分再对 $t\in J$ 平均，每个半弧上的导数所乘长度至多 $\delta/2$。求和后用 Cauchy 和 Parseval，得到
$\delta^{-1}\|F\|_2^2+\|F\|_2\|F'\|_2$。频率绝对值不超过 $N/2$，因此常数为 $4+\pi<8$。这个证明没有关于素数对的分布假设。

令 $K$ 个辅助素数组成任意非空集合 $\mathcal Q$，令 $s_*=\min_{\ell\in\mathcal Q,\,S_a>0}\ell S_a$。定义
$$
 D_\ell=\sum_a |B_a-T/\ell|,\quad
 X_\ell=\sum_a |C_a-T/\ell|,\quad
 Y_\ell=\sum_{a:S_a>0}|U_a U_b|/S_a.
$$
有 $D_\ell\le X_\ell+Y_\ell$。分别对 $C,u$ 用 (11)，第一项用 Cauchy，第二项用 $2|U_aU_b|\le U_a^2+U_b^2$ 及 $a\leftrightarrow b$ 双射，得
$$
 \sum_{\ell\in\mathcal Q} X_\ell^2\le 8N\|C\|_2^2,\qquad
 \sum_{\ell\in\mathcal Q} Y_\ell\le 8N\|u\|_2^2/s_*.
$$
所以对所有选择有
$$
 \boxed{\frac1K\sum_{\ell\in\mathcal Q} D_\ell
 \le \sqrt{8N/K}\,\|C\|_2+
 \frac{8N}{K s_*}\|u\|_2^2.}\tag{12}
$$
允许逐模数选任意复行权 $|\omega_{\ell a}|\le1$，则把 $B_a$ 换成 $T/\ell$ 所产生的加权和误差绝对值在每模至多 $D_\ell$。取权为各偏差的符号就达到该界。对行权和为零的测试，$T$ 消失。这种测试至多看到 (12) 右边的量级。

## 3. 筛后真权的量级

写 $L=\log N$，$\mathfrak S=\mathfrak S(N)$。由[双侧筛式 (2)、(3)](sieved.md)和 $V=w^2\mathfrak S_z$ 得
$$
 S\asymp s_*\asymp N\mathfrak S/L,\quad
 M\asymp N\mathfrak S/\sqrt L,\quad \mu\ll\sqrt L,\quad
 \|u\|_2^2\le\sum_n g(n)^2\le LM\ll N\mathfrak S\sqrt L.
$$
上界 $G(N)\ll N\mathfrak S$ 可直接沿用[秩笔记第 3 节](rank.md)的逐行二元上筛，那里计数对每个充分大的偶数有效。对一个模数把至多 $2\sqrt N$ 行的界相加并乘 $L^2$ 即得，无须目标选择与随机赋号。将 $C$ 展成四项，平方后用 Cauchy，
$$
 \|C\|_2^2\le4\left(L^2G_I+2\mu^2 LM+\mu^4 S\right)\ll N\mathfrak S L^2.
$$
因此
$$
 \frac{\sum_{\ell\in\mathcal Q} D_\ell}{K N\mathfrak S}
 \ll \frac{L}{\sqrt{K\mathfrak S}}+\frac{L^{3/2}}{K\mathfrak S}.\tag{13}
$$
这对根据数据选出的 $\mathcal Q$ 同样成立。比如取全部辅助素数时，右边为 $O(N^{-1/4}L^{3/2})$。对 $0<\eta\le1$，$D_\ell>\eta N\mathfrak S$ 的辅助素数至多 $O(L^2/(\eta^2\mathfrak S))$ 个。分别对 $X_\ell>\eta N\mathfrak S/2$ 和 $Y_\ell>\eta N\mathfrak S/2$ 用上节的二次及一次总和界即可。例外这里数的是同一目标的辅助素数。

## 4. 对短关系行和正余量的后果

筛去的小素数配对总量至多 $2zL^2$，而 $M^2/S=N\mathfrak S+O_D(N L^{-D})$。故 $T=G(N)-N\mathfrak S+O_D(N L^{-D})$。记
$$
 \rho_N=\mathbb E_\ell |A_\ell|/\ell,\quad
 b_N=\frac{\mathbb E_\ell\sum_{a\in A_\ell} B_a}{N\mathfrak S},\qquad
 g_N=\frac{G(N)}{N\mathfrak S}.
$$
对任意逐模数行集，(13) 给出每个固定 $D>0$ 下的双向估计
$$
 \boxed{b_N=\rho_N(g_N-1)+O_D(L^{-D}).}\tag{14}
$$
特别地，两个等行数方案在此平均下只能给出相差 $O_D(L^{-D})$ 的归一化相关。对[短关系计数](slopes.md)的 $H=\lfloor N^{1/4}/4\rfloor$，$\rho_N\to\rho=1-3\log(2)/(4\pi^2)$，因此
$$
 \liminf g_N=1+\rho^{-1}\liminf b_N .
$$
此处沿偶数取下极限，用到了 $g_N\ll1$ 和 $\rho>0$。若最终总有 $b_N\ge-.94$，便有
$$
 \liminf g_N\ge 1-.94/\rho=0.00773453032769755\ldots
$$
反向若 $\liminf g_N$ **严格大于**这个常数，则最终 $b_N\ge-.94$。在恰好等于的边界上不能反推最终的不等式。保留 $\rho_N$ 才能在 (14) 中保留任意对数精度。

这解释了为什么继续优化行数的收益有限。固定正余量要求显著强于仅有一对表示。假如存在无表示的目标，几乎所有辅助素数都会同步接近完全抵消。此处没有给 $T$ 的符号或下界，也没有证明 $-.94$。

## 5. 对秩反例的补充

对于[同阶秩构造](rank.md)的目标列，取 $v(n)=f(n)f(N-n)$。因 $\|v\|_2^2\le L^2G(N)$，由 (11) 及 Cauchy，对任意固定 $\eta>0$，除至多 $8NL^2/(\eta^2G(N))$ 个辅助素数外，所有行集同时满足
$$
 \left|\sum_{a\in A_\ell}v_a-\frac{|A_\ell|}{\ell}G(N)\right|
 \le\eta G(N).
$$
扰动的反射乘积逐点为 $-v(n)$。若行集对反射封闭且每模保留率至少 $\beta>0$，令 $\eta=\beta/2$，则保留行上的负内积模长至少 $\beta G(N)/2$。原算子范数和 Frobenius 范数不会因取行增大。对原扰动，容许内积误差 $\beta G(N)/4$ 仍要求秩 $\gg_{\beta,C}\sqrt N$。对[筛后中心化扰动](sieved.md)用第 6 节的 $o(\sqrt{N\mathfrak S})$ 范数误差，容许 $\beta G(N)/8$ 亦然。因此该障碍覆盖固定高度常数 $1/4$ 的行集，甚至覆盖数据决定的任意固定正比例反射封闭行集。上述误差与秩结论只针对构造的扰动。

## 6. 复验边界

[五条 Lean 声明](Projection.lean)验证平移恒等式、全局均值、乘积纠正项、零和测试和带误差的有理数正余量转移。[有理数回归](projection_checks.py)在五个目标上分别测试素数指示、删对权与带符号整数权，遍历所取范围内的全部辅助素数。[记录](projection.json)含 555 个模型与模数组合、559491 行，其中 81 行为空。其余 559410 行在本组数据中遗漏纠正项都会出错。上述测试未形式化 (11) 的积分估计或 (13)–(14) 的渐近证明。
