# 用素数分解去掉次弧四次矩的扭曲和假设

候选，待独立复核。下文的均方结论只涉及次弧，**不使用 (P)**。若要给整个圆的反射下界，仍须另行处理大弧。本页用[低秩格点估计](lattice.md)，替代[长素数笔记](long-prime.md)对特征的输入。

## 1. 目标与短截断

仍用[自适应分割](adaptive.md)的记号，固定
$$
Q=\lfloor T^{.498}\rfloor,\quad K_1=\lfloor T^{.498}\rfloor,\quad L=\log T .
$$
两张排列各有至多 $J_0$ 个区间，分割与单位球向量可在看到目标后再定。同一组半径 $Q/(qT)$ 的弧用于整个 $T/2<N\le T$。主张
$$
 \sum_{T/2<N\le T}
 \sup |\mathcal R_{\mathfrak m}(N)|^2
 \ll_\varepsilon J_0^2 T^{2.502+\varepsilon}. \tag{1}
$$
本页所有 $\varepsilon$ 可先缩小以吸收固定次数乘积和对数。两个核心数值关系是 $2\cdot.249=.498$ 和 $1-.498+.498/2=.751$。

保留前四棵树，去掉素数树。在 $a,p>X_*=(T/2)^{.249}$ 上先固定平方自由余因子、$p\nmid a$、$a\le T$ 和 $p\le T$，按 $a\sim A,p\sim P$ 分二倍块，只取 $W=AP\le T$ 的块。原支集 $ap<N$ 全在这些块内，延伸后 $ap\le4T$。用两份有限 Fourier 展开同时分离素数和乘积端点。若单纯在每个素数区间上作一阶导数估计，分别计算再相加可能损失区间数。

## 2. 半整数端点和平方核

对 $p\in(X,Y]$ 或 $p>Y$ 和 $ap<N$，把所有端点改到隔开相同整数的半整数，乘积左端可取 $3/2$，无穷右端截在 $2\lfloor T\rfloor+1/2$。在 $\log p,\log(ap)$ 上取周期 $H=4\log(4T)$。将阶 $M=\lfloor K_1/4\rfloor$ 的 Fejér 核 $\frac1M(\sin(\pi Mu)/\sin(\pi u))^2$ 平方后除以积分，$u$ 为周期归一到 1 的坐标。平方后积分 $\asymp M$，由 $|u|\le c/M$ 的下界和全圆上界 $\min(M,1/(M u^2))$ 得到。用这个非负核与区间指示卷积，得到 $[0,1]$ 值多项式，次数小于 $K_1$。系数由与 $N$ 无关的 $O(1/(1+|k|))$ 控制。因而给 $a,p$ 乘上的幂的指数虚部绝对值 $\ll K_1$。

离端点 $B$ 的近似误差为 $O(\min(1,(H/(M|\log(x/B)|))^3))$，由核在相应圆距以外的积分得到。变量与端点都在小于半周期的区间内。对素数端点有
$$
 \sum_{B/2<p\le 2B}\frac1p\min\left(1,\left(\frac{HB}{M|p-B|}\right)^3\right)
 \ll H/M .
$$
放宽到整数后将 $j+1/2$ 的距离逐个列出，若 $HB/M\ge1$ 则未除以 $B$ 的和 $\ll HB/M$，否则 $\ll(HB/M)^3$，两种都足够。远处限于 $p\le T$ 的和 $\ll L(H/M)^3$。每个 $p$ 有至多 $4T/p$ 个余因子。整数乘积端点同样有不带 $1/p$ 的误差和 $\ll TH/M$，每个乘积的表示重数和权范数只付 $O_\varepsilon(T^\varepsilon)$。

各段不交，在合成向量后用 Cauchy 合并同一个整数的不同表示，原和与近似和的系数平方和各 $\ll_\varepsilon T^{1+\varepsilon}$，误差平方和 $\ll_\varepsilon T^{1+\varepsilon}/K_1$。由 Parseval 和 Cauchy，反射误差对每个目标 $\ll_\varepsilon T^{1+\varepsilon}/\sqrt{K_1}$。先平方再对目标求和，总成本已满足 (1)。

## 3. 区间分解与平衡块

只需对每个固定扭曲、固定树层、固定二倍块证明
$$
 \int_{\mathfrak m}\left\|\sum_{a\sim A,\ p\sim P}
 b_a(\log p)p^{i\tau}e(\gamma ap)\right\|^4d\gamma
 \ll_\varepsilon T^{2.502+\varepsilon}. \tag{3}
$$
这里 $\|b_a\|\le\tau_0(a)$，$\tau_0$ 表示正约数个数。重合 $p\mid a$ 的项按[格点笔记第 6 节](lattice.md)在四次矩中删去。$P\le A$ 时用该笔记的短素数版本，$P\gg T^{.249}$ 足够。$P>A\ge W^{1/3}$ 时直接用一般版本，因为 $W^3/W^{1/2}\le T^{2.5}$。$W\le T^{5/6}$ 时用总质量平方乘全圆 Parseval 即可。余下
$$
 W>T^{5/6},\qquad A<W^{1/3},\qquad P>W^{2/3}.
$$
把素数权换成 $\Lambda$，高次幂项的总范数 $\ll_\varepsilon AP^{1/2}T^\varepsilon\le T^{2/3+\varepsilon}$，全圆平方积分也 $\ll_\varepsilon AP^{1/2}T^\varepsilon$。由 $\mu*1$ 是卷积单位、$\Lambda*1=\log$，取 $V=W^{1/3}$，对整数 $l\sim P$ 有
$$
 \Lambda(l)=
 \sum_{d\mid l,\ d\le V}\mu(d)\log(l/d)
 -\sum_{der=l,\ d,e\le V}\mu(d)\Lambda(e)
 +\sum_{der=l,\ d,e>V}\mu(d)\Lambda(e).
$$
这等式对 $l>V$ 成立，长素数截断 $p>X_*$ 在本情形自动成立。按 $d,e,r$ 分二倍块，第一项视为 $e=1$。允许取 $\{1\}$ 为单独块。实际乘积 $ader$ 与 $W$ 同阶。

若有单变量尺度大于固定常数倍 $W^{2/3}$，只可能是前两项中的 $r$。其余块可分成两组，乘积尺度均在 $[c W^{1/3},C W^{2/3}]$ 内。确实，若一个尺度已在此区间，就单用该变量，否则把不超过 $W^{1/3}$ 的变量依次相乘至首次越线。第三项若 $d$ 或 $e$ 偏大，因另一个也大于 $V$，其自身仍至多 $O(W^{2/3})$。

对这样的平衡分组，用[精确对数 Fourier 展开](adaptive.md)分离固定的 $der\in(P,2P]$，可用半整数端点与半径 $1/(100T)$ 三角核。区间支集取固定常数倍 $T$ 时相应缩小半径。两组内按乘积合并，系数范数 $\ll_\varepsilon T^\varepsilon$ 来自固定阶约数界。唯一的向量 $b_a$ 只在其中一组。用[格点笔记式 (1)](lattice.md)，得到
$$
 \ll_\varepsilon T^\varepsilon W^3\big(T/(WQ)+W^{-1/2}\big)
 \ll_\varepsilon T^{2.502+\varepsilon}.
$$
这里若两组的二倍尺度乘积为 $O(T)$ 而略超 $T$，格点证明仍只损失绝对常数，按原 $T$ 定义弧，在 (4) 处用 $S\ll\sqrt T$ 即可。固定乘积区间已分离，该证明允许把乘积上端换为 $4T$。

## 4. 长整数块

令 $m=ade$，尺度为 $M_0\ll W^{1/3}$，长整数 $r\sim R$，$M_0 R\asymp W$。特别地 $M_0\gg T^{.249}$，$R\ll T^{.751}$。保留 $der\in(P,2P]$ 为 $r$ 上的一个区间，不引入任何新的扭曲。对固定 $m$ 至多有 $O_\varepsilon(T^\varepsilon)$ 组表示，对每组只需界
$$
 \sum_{r\in I\subset(R,2R]} r^{i\tau}e(\gamma m r)
$$
并允许乘 $\log r$，后者部分求和只损失 $O(L)$。取 $q\le\lceil T/Q\rceil$ 的 Dirichlet 逼近，次弧上 $Q<q\ll T^{.502}$。$m$ 不超过常数倍 $T^{1/3}$，故不同 $m$ 的 $\gamma m$ 至少相隔 $1/(2q)$。

记 $D=1+|\tau|\ll T^{.498}$。$R\gg W^{2/3}\gg T^{5/9}$，故 $D/R=o(1)$。对 $\|\gamma m\|_{\mathbb T}>10D/R$ 的项，相位按 $e(\cdot)$ 计的一阶导数单调且距整数 $\gg\|\gamma m\|$，区间和 $\ll1/\|\gamma m\|$。这可把每项写成相邻两项之差除以 $1-e(f(r+1)-f(r))$，再分部求和得到，倒数沿单调弧的总变差 $\ll1/\|\gamma m\|$。按间距求和，除距零最近的一项外合计 $\ll q L$。该最近项单独用平凡界 $R$。

对余下的近项，个数 $\ll1+qD/R$。每个区间和 $\ll R/\sqrt D$。当 $|\tau|<1$ 用长度界，否则二阶导数的模长 $\asymp D/R^2$ 且定号，一阶导数总变差 $\ll D/R=o(1)$。一阶导数到最近整数小于 $\sqrt D/R$ 的实区间长度 $\ll R/\sqrt D$，删去它后余下至多常数段，按上一段求和。于是整个长整数块的上确界
$$
 \ll_\varepsilon T^\varepsilon(R+qL+q\sqrt D)
 \ll_\varepsilon T^{.751+\varepsilon}.
$$
这一步的最后一项恰用 $.502+.498/2=.751$。全圆二次矩 $\ll_\varepsilon T^{1+\varepsilon}$ 来自固定阶约数界。两者合并证明 (3)。

## 5. 结论

在四棵树的每一层组合上，上述 $b_a$ 取所有节点的直和，单个 $a$ 的范数上限仍为 $\tau_0(a)$。因此 (3) 给出所有节点对的 Bessel 平方和界。两份 Fourier 系数各有总和 $O(L)$ 的统一上界，按[分割笔记第 5 节](adaptive.md)合并，最后加回第 2 节的逐目标近似误差，得到 (1)。

所以当 $J_0\le T^\delta$、阈值 $T^{1-\sigma}$ 时，次弧共同例外数至多 $O_\varepsilon(T^{.502+2\delta+2\sigma+\varepsilon})$。这一量词仍不允许针对各个 $N$ 重排余因子。也未给一般大弧的无条件相同结论。
