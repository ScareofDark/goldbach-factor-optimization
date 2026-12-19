# 长素数变量与自适应分割的条件性四次矩

候选推导。取[混合大筛笔记](hybrid.md)的各个定义，另假定 (P) 对全部 $q\le\lceil\sqrt T\rceil$ 有效。对 $2Q^2<T$，本页给出[格点笔记](lattice.md)式 (8) 的条件性改进
$$
 \sum_{T/2<N\le T}\sup|\mathcal R_{\mathfrak m}(N)|^2
 \ll_\varepsilon J_0^2 T^{3+\varepsilon}(Q^{-1}+T^{-.498}). \tag{1}
$$
这里 $J_0$ 是每个排列的可选段数。核心区别是长素数变量的截断不能再拆成任意多个独立素数区间向量，否则逐区间的 (P) 不会自动给平方和节省。

## 1. 删去第五棵树

保留[自适应笔记](adaptive.md)的前四棵树。对素数区间 $(X,Y]$、$(Y,T]$，以区间中第一个整数减半和最后一个整数加半为实端点，空集另取零。到对数坐标上按周期 $4\log(4T)$ 和半径 $1/(32T)$ 的三角核展开指示。对 $ap<N$ 同样处理。预固定的 $ap\le T$ 也可用另一副展开，或把它和 $ap<N$ 合为一个条件。整数 $ap\le4T$ 上各截断均精确，因 $\log$ 距离至少 $1/(2(4T+1))$，且乘积与素数均远离 1。只保留有可能非空的二倍块 $A<a\le2A,\ P<p\le2P,\ W=AP\le T$。无关频率尾在 $|k|>T^5$ 时绝对系数和 $O(T^{-8}L^2)$，即使用总变差 $O(TL^C)$ 也足够。所有系数有独立于目标的可和上界，总和 $O(L)$。

从而对每个块、层数组合和扭曲，只要估计
$$
 H(\alpha)=\sum_{a\sim A,\ p\sim P} b_a(\log p)p^{i\tau} e(\alpha ap),
 \qquad \|b_a\|\le\tau_0(a),\quad |\tau|\le T^6,
$$
其中 $\tau_0$ 是正约数个数，所有余因子上的扭曲已吸入 $b_a$。$p\mid a$ 的额外项照格点笔记第 6 节在全圆四次矩中处理。$P<A$ 的块直接使用该笔记的短素数版本。以下 $A\le P$，故 $A\le\sqrt T$。

## 2. 长素数块的逐频率估计

用 Dirichlet 逼近写 $\alpha=h/q+\beta$，$q\le\lceil\sqrt T\rceil$，$|\beta|\le 1/(q\lceil\sqrt T\rceil)$，分数既约。记 $D=1+W|\beta|$。对 $\alpha\in\mathfrak m$，
$$
 qD\ll\sqrt T,\qquad qD\ge WQ/T . \tag{2}
$$
后一条由 $q>Q$ 或 $q|\beta|>Q/T$ 给出。主张
$$
 \|H(\alpha)\|^2\ll_\varepsilon T^\varepsilon WT/Q . \tag{3}
$$

$p\mid q$ 的贡献范数至多 $O(AL^3)$，其平方可吸收，因为 $A^2\le W$。其余逐项扣除主项
$$
 H_0=\sum_{a\sim A} b_a\frac{c_q(a)}{\varphi(q)}
       \int_P^{2P} x^{i\tau}e(\beta ax)dx .
$$
积分一致 $\ll P/\sqrt D$。当 $D\le2$ 用长度界，其余在 $|\tau|\le\pi |\beta| W$ 时相位 $\tau\log x+2\pi\beta ax$ 的一阶导数单调且模长 $\gg D/P$，分部积分即可。在 $|\tau|>\pi|\beta|W$ 时二阶导数定号且模长 $\gg D/P^2$，删去一阶导数模长小于 $\sqrt D/P$ 的区间，其长 $\ll P/\sqrt D$，两侧再分部积分。$c_q$ 的约数展开给
$$
 \sum_{a\sim A}\frac{\|b_a\||c_q(a)|}{\varphi(q)}
 \ll_\varepsilon AT^\varepsilon/q,\quad
 \|H_0\|^2\ll_\varepsilon T^\varepsilon W^2/(q^2D)
 \ll_\varepsilon T^\varepsilon WT/Q .
$$

对离散单位项减去 $H_0$，取[混合大筛笔记第 3 节](hybrid.md)的向量测度，素数项加 $p^{i\tau}$、积分加 $x^{i\tau}$，故 (P) 中频率只多平移 $\tau$。**只在当前一个模数上**重做该笔记的 (5)，间距改为 $1/q$，将 $R^2$ 改为 $q$。取 $\psi(x)e(\beta W\exp x)$ 的周期 8 展开，对 $|k|\le K$ 得
$$
 \sum_{h'\bmod q}^*\sum_{|k|\le K}
 \left\|\int e(k\log y/8)\,dm_{h'}(y)\right\|^2
 \ll PL^C (A+Kq)\sum_a\|b_a\|^2,\qquad 1\le K\le T^4.
$$
低段 $K=C_0D$ 的相位系数平方和为 $O(1)$，由周期 Parseval。对指定 $h$ 用 Cauchy，再放大到全部 $h'$ 和全部低频，平方误差至多
$$
 L^C W(A+Dq)\ll L^C W\sqrt T .
$$
高段按 $K$ 分倍，用 $O_j(K^{-j})$ 的相位系数和同样的矩界，$T^4$ 外用总变差。此处不需乘积端点平滑，因为端点已先分离。这证明 (3)。全圆 Parseval 给 $\int\|H\|^2\ll WL^5$，所以这一块四次矩 $\ll_\varepsilon T^\varepsilon W^2T/Q$。

## 3. 两类合并

对固定的两组扭曲，合并各块与四棵树层数只付对数幂。节点对的积分平方和由 Bessel 与上面的四次矩控制，再在目标上用二范数三角不等式合并扭曲，正如[自适应笔记第 5 节](adaptive.md)。两侧各自的素数区间与乘积截止均可不同。四棵树只需 $O(J_0 L^4)$ 个节点，扭曲的绝对系数和只付对数幂。因此 (1) 成立。取 $Q=\lfloor T^{.498}\rfloor,\ J_0\le T^\delta$，阈值 $T^{1-\sigma}$，得到共同例外指数
$$
 .502+2\delta+2\sigma+\varepsilon .
$$
若阈值为 $T/L^2$，则 $\sigma$ 可按 0 计，对数代价并入 $\varepsilon$。再用同一 (P) 下的大弧估计，得到例外集以外的全反射下界。它只适用于两份预先固定的排列。没有排除目标依赖的任意重排，更没有排除单个坏目标。本页未判断该分组问题的优先权。
