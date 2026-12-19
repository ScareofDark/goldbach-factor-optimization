# 次弧上随目标改变的分割与算术截断

候选，沿用[向量大弧](polynomial.md)第 1 节的 $T,L,X,Y,z,Q,\theta$ 与归一化。$0<\theta<\alpha_0=.249$。本页的次弧估计不使用 (P)。只有把整个圆的下界推出来时才用到依赖 (P) 的大弧结论。

## 1. 统一的均方估计

给 $a\le T$ 两份事先固定的排列，分别用于低标签和高标签。每份可分成至多 $J$ 段，每段用一个实单位球向量。该向量再乘以 $D_X(a)$ 或 $|D_X(a)|$，允许每段分别选择。两份排列可以随 $T$ 变化，段的端点、符号、向量及维数可以在看到 $N$ 后再选。所有支集条件照旧。

**候选界。** 存在固定常数 $C$，使
$$
 \sum_{T/2<N\le T}
 \sup_{\text{上述分割及向量}}|\mathcal R_{\mathfrak m_Q}(N)|^2
 \ll_\theta T^3L^C J^2/Q. \tag{6}
$$
特别地，取 $J\le T^\delta$，$\sigma\ge0$，次弧绝对值大于 $T^{1-\sigma}$ 的共同例外集至多
$O_\theta(T^{1-\theta+2\delta+2\sigma}L^C)$。对每个固定 $\epsilon>0$，$\theta$ 可取足够接近 $.249$，代价是常数与大 $T$ 的起点依赖 $\epsilon$。于是指数为 $.751+2\delta+2\sigma+\epsilon$。这在 $2\delta+2\sigma<.249$ 时才给出密度节省。对真实权 $J=1$。若使用 (P) 与[大弧下界](polynomial.md)，可取阈值 $T/L^2$，从而对共同例外集外的偶数得到所有这些反射和 $\ge-O_\epsilon(S_N/L)$。此处的指数是对余因子分组族的上界，未拿它作原始 Goldbach 例外集的文献比较。

## 2. 通过约数增量展开绝对值

令 $X_*=(T/2)^{.249}$。预先只保留整数 $a>X_*$、$\mu^2(a)=1$，素数 $p>X_*$，$p\nmid a$，$ap\le T$。对每个 $a$ 的每个正因子 $d$ 置
$$
 \lambda_{a,d}^{+}=\mu(d),\qquad
 \lambda_{a,d}^{\rm abs}=|D_d(a)|-|D_{d-1}(a)| .
$$
$D_0=0$。两种系数的绝对值都至多 1。对 $d\mid a,d\le X$ 求和，分别精确得到 $D_X(a)$ 和 $|D_X(a)|$。后一式来自跳点差分，不能换成 $\sum|\mu(d)|$。

建五棵补零到二次幂的区间树，索引分别为
$$
 a\text{ 的预定排列位置},\quad a,\quad P^-(a),\quad d,\quad p .
$$
选择某一份排列和某一系数类型后，每个原子 $\lambda$ 包含五棵树各一个节点。$a>X,\ P^-(a)>z,\ d\le X,\ p\in(X,Y]$ 或 $p>Y$ 都是选择单个区间，因此每个可选段可以拆成 $O(L^5)$ 个原子。选出的原子不重复。预定排列和自然大小都建树，是为了避免把按大小的截断误当作任意排列中的前缀。

## 3. 用乘法相位分离 $ap<N$

取周期 $H=4L$，将 $[0,\log(N-1/2)]$ 的指示在周期上与半径 $1/(8T)$、总质量 1 的三角核卷积。在 $2\le ap\le T$ 的整数乘积处精确得到
$$
 1_{ap<N}=\sum_{k\in\mathbb Z} c_k(N)\,a^{2\pi i k/H}p^{2\pi i k/H}.
$$
距截止点的对数距离至少 $1/(2(T+1))$。由区间与三角核的 Fourier 系数，
$|c_k(N)|\le b_k\ll(1+|k|)^{-1}\min(1,(TH/(1+|k|))^2)$，故 $\sum_k b_k\ll L$。这一步只把纯虚次幂引入两侧，各频率仍位于原次弧。

## 4. 每层所有原子的向量估计

记
$$
 F_{\lambda,k}(\gamma)=
 \sum_{\substack{a,p,d\ {\rm 在原子内}\\d\mid a,\ ap\le T}}
 \lambda_{a,d}(\log p)(ap)^{2\pi i k/H} e(\gamma ap),
 \qquad W_k(\gamma)=\sum_\lambda |F_{\lambda,k}(\gamma)|^2.
$$
所有固定支集条件与系数类型均随原子保留。候选界为
$$
 \sup_{\mathfrak m_Q} W_k\ll_\theta T^2 L^{C_0}/Q,\qquad
 \int_{\mathbb T}W_k\ll T L^{C_0} \tag{7}
$$
且对任意 $k$ 一致。

固定类型与五棵树的层数。前四个节点编码到向量 $b_a$，分量为该 $d$ 节点的系数和乘 $a^{2\pi i k/H}$，其范数至多 $\tau(a)$。第五个节点编码为标准基向量 $e_{J(p)}$，每项向量为 $b_a\otimes e_{J(p)}$。对 $a\asymp U,\ p\asymp V$ 的二倍块，$UV\le T,\ U,V\gg T^{.249}$。先放宽 $p\nmid a$，增加的全体向量范数至多 $O(TL^2/X_*)$，由 $\tau(pb)\le2\tau(b)$。对 $p$ 用 Cauchy 时，保留
$$
 \sum_p \left\| \Big(\sum_{a:\ ap\le T} b_a e(\gamma ap)\Big)
 \otimes e_{J(p)}\right\|^2
 =\sum_p \left\|\sum_{a:\ ap\le T} b_a e(\gamma ap)\right\|^2.
$$
因此可把素数扩至所有整数，不必对素数节点的个数付费。取既约近似 $b/q$，
$q\le\lceil T/Q\rceil$，$|\gamma-b/q|\le1/(q\lceil T/Q\rceil)$，则 $\gamma\in\mathfrak m_Q$ 保证 $q>Q$。展开平方，同一差的系数绝对值和 $\ll UL^3$。乘积限制在 $p$ 上给单个区间。由[同一间距估计](../shared-2026-12-16/minor.md)第 2 节，块范数平方
$$
 \ll UV L^5 (1+U/q)(V+qL)\ll_\theta T^2 L^6/Q.
$$
这里 $U,V\ll T^{1-.249}\ll T/Q$，$UV/q\le T/Q$。对块求和、对层数及有限多个类型相加只损失对数幂。第二条用 Parseval，每个 $n$ 每组层数上绝对值总和至多 $\tau(n)\log n$。由此得 (7)。

## 5. 共同例外集

记 $M_{\lambda,\nu}^{k,l}(N)$ 为 $1_{\mathfrak m_Q}F_{\lambda,k} F_{\nu,l}$ 的第 $N$ 个 Fourier 系数。由 Bessel 及 (7)，
$$
 \sum_N\sum_{\lambda,\nu}|M_{\lambda,\nu}^{k,l}(N)|^2
 \le\int_{\mathfrak m_Q} W_kW_l\ll_\theta T^3L^{2C_0}/Q .
$$
对于每个 $N$，总共至多选 $O(JL^5)$ 个原子。把对应节点对上的向量内积用 1 控制，Cauchy 给出
$$
 \sup|\mathcal R_{\mathfrak m_Q}(N)|
 \ll J L^5 \sum_{k,l} b_k b_l
 \left(\sum_{\lambda,\nu}|M_{\lambda,\nu}^{k,l}(N)|^2\right)^{1/2}.
$$
最后在 $N$ 上用二范数三角不等式，得到 (6)。允许的所有分割共享这一个上界。这里无须按 $X,Y,z$ 的变化分别复制均方估计。只要满足同样的坐标支集，节点对上的标量还可以换成任意模长至多 1 的联合权。

## 6. 仍然失去的东西

例如取 $\delta=.1$、阈值 $T/L^2$，候选共同例外指数为 $.951+\epsilon$。某个给定目标的任意高标签符号串可能需要接近 $T^{.498}$ 段。即使只留真实符号，均方估计仍允许孤立的巨大负值。若 $Q$ 只取对数幂，上述方法也能重现原先的对数节省，此时大弧可用小模数素数等分布，无需 (P)。
