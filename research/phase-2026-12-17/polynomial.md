# 可增长分母下的向量大弧

2026 年 12 月 16 日夜至 17 日。候选推导。下文把所需的素数估计写作独立假设 (P)。所有幂次结论都应连同该假设阅读。经典小模数 Siegel–Walfisz 本身不提供 (P)。

## 1. 目标、参数、输入

沿用[共享向量模型](../shared-2026-12-16/major.md)，$T/2<N\le T$ 为偶数，$L=\log T$，
$\alpha_0=.249,\ X=N^{\alpha_0},\ Y=N^{.502},\ z=N^{.001/\lceil\sqrt{\log N}\rceil}$。
对 $a>X$、平方自由、无素因子 $\le z$ 的 $a$，给定实向量 $u_a,v_a$，模长均不超过
$|D_X(a)|=|\sum_{d\mid a,\ d\le X}\mu(d)|$。其他 $a$ 均赋零。定义
$$
 f(n)=\sum_{ap=n,\ p>X,\ p\nmid a}(\log p)
 (1_{p\le Y}u_a+1_{p>Y}v_a),\qquad
 F(\gamma)=\sum_{n<N}f(n)e(\gamma n),\qquad e(y)=\exp(2\pi i y),
$$
其中 $p$ 始终是素数。复点积取双线性延拓，范数取 Hermitian 范数。记
$\mathcal R_E=\int_E F(\gamma)\cdot F(\gamma)e(-N\gamma)\,d\gamma$，
$S_N=N\mathfrak S(N)$，$\mathfrak S(N)$ 是通常的二元 Goldbach 奇异级数。

取整数 $Q=\lfloor T^\theta\rfloor$，$0<\theta<\alpha_0$。每个既约 $h/q$，$q\le Q$ 的弧半径为 **$Q/(qT)$**，包括零频率，由 $2Q^2<T$ 知弧互不相交。并集为 $\mathfrak M_Q$，补集为 $\mathfrak m_Q$。本页的目标是
$$
 \boxed{\mathcal R_{\mathfrak M_Q}\ge -O_\theta(S_N/L).} \tag{1}
$$
向量、维数、$N$ 可以任意改变。旧推导的分母只能取固定对数幂。本页尤其要处理含大于 $z$ 的素因子的模数和不等宽的弧。

**输入 (P)。** 对 $T^{.249}/4\le P\le T$，区间 $I\subset[P,2P]$，任意 $q\le Q$ 的 Dirichlet 特征 $\chi$ 和 $|t|\le T^8$，设某个固定 $C$ 满足
$$
 \left|\sum_{p\in I}(\log p)\chi(p)p^{it}
       -1_{\chi=\chi_0}\int_I x^{it}\,dx\right|\ll P^{1/2}L^C . \tag{P}
$$
区间可开闭。该式所需的模数小于素数下界。这里把 (P) 单列为输入，对任意素数列的实际误差没有作无条件断言。下文还给出较弱输入对应的范围。

## 2. 在同一分母上合并所有分子

在二倍矩形 $A<a\le2A,\ P<p\le2P$ 内，先保留 $a$ 上的任意向量 $b_a$，$\|b_a\|\le2\tau(a)$，$p$ 在一条固定的子区间 $I$ 上。低高标签各作一次。$A,P\gg T^{.249}$，$AP\le T$，暂不加 $ap<N$。令 $c_q$ 为 Ramanujan 和。对每个单位 $h\bmod q$，在 $1\le y\le4$ 上取向量测度
$$
 dm_h(y)=\sum_a b_a\left[\sum_{p\in I}\log p\,e(hap/q)\delta_{ap/(AP)}(dy)
  -\frac{c_q(a)}{\varphi(q)}\int_I\delta_{ax/(AP)}(dy)\,dx\right].
$$
内层的积分表示 Lebesgue 测度的推前。对 $|t|\le T^8$，我们需要
$$
 \sum_{h\bmod q}^{*}\left\|\int y^{it}\,dm_h(y)\right\|^2
 \ll L^{C_1}\tau(q)^2 q P(1+A/q)A. \tag{2}
$$

按 $g=(a,q)$ 分组，$m=q/g$，$a=g r$。定义
$$
 B_j=\sum_{r\equiv j\bmod m} b_{gr}(gr)^{it},\qquad
 E_j=\sum_{p\in I}(\log p)p^{it}e(jp/m)-\frac{\mu(m)}{\varphi(m)}\int_I x^{it}dx,
$$
其中 $j$ 取模 $m$ 单位类并保留 $a$ 的区间。因为 $c_q(a)/\varphi(q)=\mu(m)/\varphi(m)$，该组的误差向量除去单位复数后为 $\sum_j B_jE_{hj}$。对单位群作乘性 Fourier 变换。每个未归一化 Fourier 系数 $\sum_j E_j\overline{\chi(j)}$ 的模长至多 $\sqrt m P^{1/2}L^C$。确实，代换 $j\mapsto jp$ 给出 Gauss 和乘以 (P) 的误差，主特征时 Gauss 和恰为 $\mu(m)$。对非本原特征也有模长上界 $\sqrt m$，因为加性 Parseval 对所有频率给出平方和 $m\varphi(m)$，其中 $\varphi(m)$ 个单位频率的模长相等。包括 $m=1$ 的平凡群。

单位群上的卷积算子二范数至多为该最大 Fourier 系数。由 $\varphi(q)/\varphi(m)\le g$，提升到模 $q$ 后，对该组的平方和上界为 $O(qPL^{2C}\sum_j\|B_j\|^2)$。群的正交式逐坐标相加，无维数损失。每个 $j$ 对应模 $q$ 的单个剩余类，故
$$
 \sum_j\|B_j\|^2\le (1+A/q)\sum_{(a,q)=g}\|b_a\|^2 .
$$
所有 $g$ 用 Cauchy 合并，再用 $\sum_{a\le2A}\tau(a)^2\ll AL^3$ 得 (2)，这里保守多留一个 $\tau(q)$。关键节省来自 $1+A/q$，若先对 $a$ 取绝对值，相应的因子约为 $A$。

## 3. 把乘法频率换成弧上的加法频率

在 (2) 的 Hilbert 直和中写 $m=(m_h)_h$。令 $M$ 为 (2) 右端平方根，常数取充分大，$M\ge1$。总变差 $\|m\|_{\rm TV}\ll T^3$ 由平凡估计足够。令 $D=APQ/(qT)$。则
$$
 \int_{-D}^{D}\left\|\int 1_{y<N/(AP)} e(sy)\,dm(y)\right\|^2\,ds
 \ll D M^2 L^2+ D q L^{O(1)}. \tag{3}
$$

给出截断细节。写 $x=\log y$，用周期 8，测度支集在 $[0,\log4]$。取区间 $[-1,\log((N-1/2)/(AP))]$ 的指示，右端若超过 2 就截在 2，若小于 $-1$ 则取空集。用支集半径 $1/(16T)$、质量 1 的三角核作周期卷积，得 $b(x)$。整数 $ap$ 上精确复现 $ap<N$，因为对最靠近半整数的那两个整数，其对数距离至少 $1/(2(T+1))$。连续项的差仅在 $|ax'-N|\le2$ 时可能出现，$x'$ 是原素数积分变量，故每个分子的代价 $\ll\sum_{a\asymp A}\tau(a)/a\ll L$。这给出 (3) 的第二项。

三角核给出 $|\widehat b(k)|\ll (1+|k|)^{-1}\min(1,T^2/(1+|k|)^2)$。因此对所有 $|k|\le T^4$，新测度 $b(\log y)dm$ 的矩 $\int e(k\log y/8)b(\log y)\,dm$ 的模长至多 $O(ML)$。证明时把 $b$ 的 Fourier 级数截至 $T^5$，系数绝对和 $O(L)$，尾部乘总变差为 $O(T^{-5})$，使用的实扭曲频率不超过 $T^8$。

取光滑函数 $\psi$ 支撑于 $(-1,2)$，在 $[0,\log4]$ 恒为 1。将 $\psi(x)e(s\exp x)$ 按同一周期展开。对 $|k|>C_0(1+D)$ 及 $|s|\le D$，系数为 $O_j(|k|^{-j})$，因为相位 $s\exp x-kx/8$ 的导数模长 $\gg|k|$，其更高导数 $O_j(|k|)$。$C_0$ 是充分大的绝对常数。至 $T^4$ 的这一段用刚得的 $O(ML)$，余尾用总变差，贡献的范数逐点 $\ll ML$。对 $|k|\le C_0(1+D)$ 的低段，当 $D<1$ 直接求和。当 $D\ge1$，低段可写成
$$
 8^{-1}\int\psi(x)e(s\exp x)\sum_{|k|\le C_0(1+D)}v_k e(-kx/8)\,dx ,
$$
其中 $v_k$ 是上述新测度的矩。先换元 $y=\exp x$，对 $s$ 作全实线 Plancherel，雅可比在支集上有界。再用 $x$ 的周期正交性，平方积分至多 $O(\sum_k\|v_k\|^2)\ll DM^2L^2$。这证明 (3)。这里低频段没有逐点付 $D$ 再平方。

## 4. 误差总能量

在每条弧内记 $\gamma=h/q+\beta$。将 (3) 除以 $AP$ 并对 $q$ 求和，利用 (2)，该矩形的误差平方积分至多
$$
 \ll L^{C_2}\frac QT\sum_{q\le Q}\tau(q)^2 P A(1+A/q)
 \ll L^{C_3}(Q^2+TQ/X). \tag{4}
$$
这里用 $\sum_{q\le Q}\tau(q)^2/q\ll L^4$，$AP\le T,\ P\gg X$。矩形只有 $O(L^2)$ 个，Cauchy 合并只改变对数幂。$p\mid a$ 的项从实权移除，误差按全圆 Parseval 估计，支集包含在某个 $p>X$ 满足 $p^2\mid n$ 的位置，大小至多 $O(T/X)$，每点 $\ll L\tau(n)$，所以误差平方积分 $\ll_\epsilon T^{1+\epsilon}/X$。这里没有按弧数重复付该项。

于是 $F$ 在这些弧上的近似为
$$
 P_q(\beta)=\int_0^N H_q(t)e(\beta t)\,dt,\qquad
 H_q(t)=\frac1{\varphi(q)}\!\left[
 \sum_{a<t/X}\frac{c_q(a)u_a}{a}+
 \sum_{a<t/Y}\frac{c_q(a)(v_a-u_a)}{a}\right].
$$
近似不依赖分子 $h$，因 $h$ 是单位。记所有弧上的误差为 $E$。由 $\theta<.249$，$\|E\|_2^2\ll_\theta T^{1-\eta}$，其中可取 $\eta=(.249-\theta)/2$。$\|F\|_2^2\ll TL^5$ 由 $\sum_{p\mid n}\log p\le\log n$ 得到。故将 $F\cdot F$ 换成 $P_q\cdot P_q$ 的积分误差至多 $\|E\|_2(2\|F\|_2+\|E\|_2)\ll_\theta T^{1-\eta/3}$。

若把 (P) 中的 $P^{1/2}$ 改成 $P^{1-\rho}$，$0<\rho\le1/2$，(4) 可保守地改为 $\ll L^{C_3}TQ/X^{2\rho}$，因为 $q\le Q<A$ 对充分大 $T$ 成立。故对 $\theta<2\rho\alpha_0$ 仍有固定幂次余量。

## 5. 含大素因子的模数

分子求和给出 $c_q(N)$。由 $|c_q(a)|\le\sum_{d\mid q,\ d\mid a}d$，$\tau(db)\le\tau(d)\tau(b)$，
$$
 \|H_q\|_\infty\ll \frac{L^2}{\varphi(q)}\sum_{d\mid q}\tau(d)
 \le \frac{L^2\tau(q)^2}{\varphi(q)} .
$$
Plancherel 于是把含某个 $\ell>z$ 的模数的总贡献绝对值压到
$$
 \ll TL^4\sum_{\exists\ell>z:\ \ell\mid q}
 \frac{\tau(q)^4|c_q(N)|}{\varphi(q)^2}
 \ll TL^{C_4}/z. \tag{5}
$$
最后的无穷级数为正。按 $\ell^j$ 分解，用 $|c_{\ell^j}(N)|\le(\ell^j,N)$ 得到去掉常数项后的局部和在 $\ell\mid N$ 时 $\ll1/\ell$，其余 $\ll1/\ell^2$。全乘积 $\ll L^{O(1)}$ 由素数倒数和上界，指定一个 $\ell>z$ 的损失 $\ll(1+\log N)/z$。这一步没有假设所有 $q\le Q$ 自动与 $a$ 互素，也没有把 $q>z$ 的全部贡献删去。

## 6. 先固定偏移再合并模数

其余模数的所有素因子都 $\le z$，故 $H_q=\mu(q)H/\varphi(q)$，其中 $H=H_1$。写 $W(\beta)=P_1(\beta)$。对固定 $|\beta|\le Q/T$，所有允许模数的系数之和为
$$
 K(\beta)=\sum_{\substack{q\le \min(Q,Q/(T|\beta|))\\P^+(q)\le z}}
 \frac{\mu(q)^2c_q(N)}{\varphi(q)^2}.
$$
在 0 取上限 $Q$，约定 1 为光滑数。按 $q=de$，$d\mid\operatorname{rad}N,(e,N)=1$ 分组，和[原证明第 4 节](../shared-2026-12-16/major.md)一样，每个固定 $d$ 保留 $e=1$，其余 $e$ 的绝对值和小于 $\exp(\pi^2/24)-1<1$。故逐点 $0<K(\beta)\ll\mathfrak S(N)$。$K$ 是偶函数。写 $e(-N\beta/2)W(\beta)=U+iV$，主项等于
$$
 \int_{-Q/T}^{Q/T}K(\beta)(\|U\|^2-\|V\|^2)\,d\beta
 \ge -O(\mathfrak S(N))\int_{\mathbb R}\|V\|^2\,d\beta .
$$
原证明第 2、5 节由最小素因子约数配对和中点反射给出 $\int\|V\|^2\ll N/(\log z)^2$。结合 (4)、(5)，式 (1) 得证，仍待独立复核。核心限制是 (P) 与 $\theta<.249$，本页没有把零点假设转为已验证输入，也没有推断全体次弧下界。
