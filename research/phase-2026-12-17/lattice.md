# 次弧上双线性和的四次矩与低秩格点

候选证明，2026 年 12 月 17 日。没有使用 (P)。本页的“秩”指三维实空间中整数点张成的维数。它用来区分频率之间的近似整数关系，不按目标 $N$ 作任何数值筛选。

## 1. 估计

设 $2Q^2<T$，$\mathfrak m$ 是[同一组大弧](hybrid.md)的补集。设 $1\le S\le A,\ W=SA\le T$，两组有限维 Hilbert 空间系数满足 $\|b_s\|,\|c_a\|\le1$。写 $s\sim S$ 表示 $S<s\le 2S$，其余同理。定义
$$
 H(\alpha)=\sum_{s\sim S,\ a\sim A,\ sa\le T} b_s\otimes c_a\,e(sa\alpha).
$$
零系数允许任意支集。对固定 $\varepsilon>0$，候选界为
$$
 \int_{\mathfrak m}\|H(\alpha)\|^4d\alpha
 \ll_\varepsilon T^\varepsilon W^3
 \left(\frac{T}{WQ}+S^{-3/2}\right). \tag{1}
$$
若 $b_s$ 只支撑在素数上，则 $S^{-3/2}$ 可换成 $S^{-2}$。当额外项 $1/A$ 大于 $T/(WQ)$ 时须保留 $1/A$。实际上 $Q<T^{1/2},\ S\le \sqrt T$ 保证 $1/A\le T/(WQ)$。

## 2. 对偶后的核

对可测集 $E\subset\mathfrak m$，令 $\mu=|E|>0,\ J=W\mu$。对每个 $\alpha$ 选单位球向量 $v(\alpha)$ 使 $\langle H(\alpha),v(\alpha)\rangle=\|H(\alpha)\|$，可用归一化与零处赋零。先对长变量 $a$ 用 Cauchy，再展开平方，得到
$$
 \left(\int_E\|H\|\right)^2
 \ll A\int_E\int_E K(\alpha,\beta)\,d\beta\,d\alpha,\quad
 K=\sum_{s,t\sim S}\min(A,\|s\alpha-t\beta\|_{\mathbb T}^{-1}). \tag{2}
$$
零频率上取 $A$。具体地，先用 $b_s$ 对 $v$ 的第一因子作偏内积，所得长变量空间的向量范数至多 1，与 $a$ 无关。展开后 $a$ 的两个乘积限制交成一个区间，几何和可用上述上界的常数倍。零系数的 $s,t$ 可删去，长变量的素数条件在 Cauchy 中放宽。$K$ 由下列计数的 $O(\log(2T))$ 个二倍段控制
$$
 K\ll\sum_{D=1,2,4,\ldots\le 2A}\frac AD\, M_D,\quad
 M_D=\#\{s,t\sim S,\ n\in\mathbb Z:\ |s\alpha-t\beta-n|\le D/A\}. \tag{3}
$$
最后一段覆盖全部距离。限制素数时，只数素数 $s,t$。

## 3. 两个及以上独立方向

把 $(s,t,n)$ 映为 $(s/S,t/S,(s\alpha-t\beta-n)A/D)$，所有点都在一个绝对有界的球内。该线性映射把整数格变成余体积 $A/(DS^2)$ 的格。若被计点张成三维，则 $M_D\ll S^2 D/A$。理由是把原点一并加入，三维凸包可剖成内部不交的四面体并用上全部点。每个体积至少 $A/(6DS^2)$，每个顶点至少出现一次。剖分可先对凸包面三角化并由顶点连结不邻接的三角形，再依次插入余点，落在公共面或边时同时细分其所有邻接单形。二维同理用三角形和面积。

若张成平面，设平面在原整数坐标中的本原法向量为 $(r,w,h)$。任意两个独立整数点的叉积是这个向量的非零整数倍。映射后的叉积由逆转置乘行列式给出，故每个非退化三角形的面积至少是下式的一半
$$
 \max\big\{|h|/S^2,\ A|r+h\alpha|/(SD),\ A|w-h\beta|/(SD)\big\}.
$$
这里平移一个顶点后仍在同一过原点平面。若 $|h|>Q$，由第一项得 $M_D\ll S^2/Q$。若 $0<|h|\le Q$，次弧条件给 $|r+h\alpha|>Q/T$，约分只会增强该判定。若 $h=0$ 则 $r,w$ 至少一个为非零整数。于是三维和二维统一给出
$$
 M_D\ll D S^2 T/(WQ). \tag{4}
$$
这一步保留 $T/W$，因为定义次弧时的总尺度为 $T$。

## 4. 只有一个独立方向

若点集非空且秩为一，所有点都是同一个本原整数向量 $(u,v,m)$ 的正整数倍，其中 $u,v>0$。令 $U\le\max(u,v)<2U$ 为二倍段，$1\le U\le2S$。$u,v$ 均与 $U$ 同阶，倍数与 $S/U$ 同阶，因此
$$
 M_D\ll S/U,\qquad |u\alpha-v\beta-m|\ll DU/W.
$$
固定 $\alpha$。对每个 $u,v$，映射 $\beta\mapsto v\beta\bmod 1$ 保持圆上均匀测度。该段可能的 $\beta$ 的总测度至多 $O(DU^3/W)$。对 $\beta\in E$ 积分，除以 $\mu$，并把 (3) 中的因子 $A/D$ 乘回后，相对 $AS^2$ 的贡献为
$$
 \ll \frac1S\min\left(\frac1{DU},\frac{U^2}{J}\right)
 \ll \frac1S\min(1,J^{-1/3}). \tag{5}
$$
这里取两项的幂加权几何平均，亦可在 $U=J^{1/3}$ 分开。

若 $s,t$ 必须是素数，$s\ne t$ 时倍数只能为 1。$s=t$ 且 $s\nmid n$ 时仍为 1。这些情形 $M_D\le1$，其归一化贡献至多 $S^{-2}$。余下只有 $(u,v)=(1,1)$，$\|\alpha-\beta\|_{\mathbb T}\ll D/W$，归一化贡献至多
$$
 S^{-1}\min(1,J^{-1}). \tag{6}
$$
同一秩一集合只能有一个本原方向，不能把不同方向各算一次后继续用 $M_D\le1$。

## 5. 从大值到四次矩

取 $E=\{\alpha\in\mathfrak m:\|H\|\ge V\}$。合并 (2)–(5)，记 $B=T/(WQ)$，$L=\log(2T)$，有
$$
 V^2/W^2\ll L^2\big(B+S^{-1}\min(1,J^{-1/3})\big).
$$
另由 Parseval 与同一乘积的表示数至多 $\tau(n)$，$\int_{\mathbb T}\|H\|^2\ll WL^3$，故 $V^2/W^2\ll L^3/J$。每一大值段的四次矩除以 $W^3$ 至多为常数乘 $J(V^2/W^2)^2$。若 $B$ 主导，两个界各用一次即得 $O(L^5 B)$。否则对 $J\le S^{3/2}$ 用 $J^{1/3}/S^2\le S^{-3/2}$，对 $J>S^{3/2}$ 用 $1/J$。素数短变量时将 $S^{-2}$ 并入 $B$，(6) 的平方乘 $J$ 直接 $\ll S^{-2}$。将 $1\le V\ll W$ 分二倍段，低于 1 的部分用平凡界，得到 (1) 及其素数版本。

## 6. 应用于随目标选择的五重分割

[分割笔记](adaptive.md)第 4 节的每个固定层数组合、固定乘法扭曲和固定二倍块都具有上述张量系数形式，除去 $p\nmid a$ 限制。系数上限 $\tau(a)\log T\ll_\varepsilon T^\varepsilon$，可先缩放后重新指定 $\varepsilon$。被删去的 $p\mid a$ 项支撑在 $O(T/X_*)$ 个位置，每点向量范数 $\ll_\varepsilon T^\varepsilon$。全圆四次矩由上确界平方乘 Parseval 至多 $O_\varepsilon(T^{3+\varepsilon}/X_*^3)$。所有二倍块和层数组合的数目为对数幂，$S\gg T^{.249}$。所以对分割笔记里的 $W_k=\sum_\lambda |F_{\lambda,k}|^2$，
$$
 \int_{\mathfrak m} W_k^2\ll_\varepsilon T^{3+\varepsilon}
 (Q^{-1}+T^{-.3735}). \tag{7}
$$
这里 $Q$ 可取任意 $2Q^2<T$。两频率 $k,l$ 的乘积改用 Cauchy，照分割笔记第 5 节的 Bessel 证明，若每张表至多 $J_0$ 段，
$$
 \sum_{T/2<N\le T}\sup|\mathcal R_{\mathfrak m}(N)|^2
 \ll_\varepsilon J_0^2 T^{3+\varepsilon}(Q^{-1}+T^{-.3735}). \tag{8}
$$
$J_0\le T^\delta$，阈值 $T^{1-\sigma}$，$Q\ge T^{.3735}$ 时，共同例外指数变成 $.6265+2\delta+2\sigma+\varepsilon$。该结论只管次弧。将其与[扩大分母的大弧](hybrid.md)合用来控制完整反射和，需要该页的 (P)。在 $p$ 为短变量的那些块上，(7) 的 $.3735$ 可改为 $.498$。对其余块作同样替换仍需另证。
