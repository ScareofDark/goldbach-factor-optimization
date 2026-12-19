# 接近平方根的分母与素数标签共振

候选推导，2026 年 12 月 17 日。这里自证所用的混合大筛。唯一另加的素数输入是[基础笔记](polynomial.md)的 (P)，**模数上限同步升至本页的 $Q$**。本页把两项不需要 (P) 的消去单独列出。所有估计均保留单个偶数 $N$，没有对 $N$ 取平均。

## 1. 具体主张

沿用 $T/2<N\le T,\ L=\log T,\ X=N^{.249},Y=N^{.502},z=N^{.001/\lceil\sqrt{\log N}\rceil}$ 以及 $u_a,v_a,F,H_q,P_q,\mathcal R$ 的定义。取正整数 $Q$，$2Q^2<T$。在每条弧 $h/q+\beta,\ q\le Q,\ (h,q)=1,\ |\beta|\le Q/(qT)$ 上置 $\mathcal P=P_q(\beta)$。取 $q=1$ 的分子为 0。大弧记为 $\mathfrak M$，所有弧上的范数指分子与分母用计数测度、偏移 $\beta$ 用 Lebesgue 测度的直和。以下省去下标的 $L^2$ 范数均限于这些弧。

先放宽 $p\nmid a$，记所得和为 $F^*$。对每个分母只取 $p\mid q$ 的那部分，记为 $B$。把其余部分记为 $U=F^*-B$。本页的三个估计是
$$
\begin{split}
 \|U-\mathcal P\|_2^2 &\ll L^C(T/X+Q^2) \qquad\text{在 (P) 下}, \tag{1}\\
 \|B\|_2^2 &\ll TL^C, \tag{2}\\
 \left|\int_{\mathfrak M} (2\mathcal P\cdot B+B\cdot B)e(-N\gamma)d\gamma\right|
 &\ll TL^C/\sqrt X . \tag{3}
\end{split}
$$
$C$ 可逐行增大，独立于实向量维数。式 (2)、(3) 无须素数分布输入。第三式要利用反射相位。若先把整个 $B$ 用平方积分丢掉，第二式的量级会过大。

$\|F^*-F\|_{L^2(\mathbb T)}^2\ll TL^C/X$，因为按 $p>X,\ p^2\mid n$ 展开，$\tau(p^2m)\le3\tau(m)$，$\sum_{m\le V}\tau(m)^2\ll V L^3$。另有 $\|F^*\|_{L^2(\mathbb T)}^2\ll TL^5$，由 $\sum_{p\mid n}\log p\le\log n$。由基础笔记第 5 节的 $H_q$ 界与 Plancherel，
$\|\mathcal P\|_2^2\ll TL^4\sum_{q\le Q}\tau(q)^4/\varphi(q)\ll TL^C$，最后用 $q/\varphi(q)\le\tau(q)$。结合 (1)–(3) 和 Cauchy 得
$$
 \left|\mathcal R_{\mathfrak M}-\int_{\mathfrak M}\mathcal P\cdot\mathcal P\,e(-N\gamma)d\gamma\right|
 \ll L^C(T/\sqrt X+\sqrt T Q). \tag{4}
$$
主项按[基础笔记第 5–6 节](polynomial.md)原样处理，那里只需弧不交、$N$ 偶与 $a$ 粗糙。因此在扩大的 (P) 下，对任意固定 $0<\theta<1/2$ 和 $Q=\lfloor T^\theta\rfloor$，
$$
 \mathcal R_{\mathfrak M}\ge -O_\theta(S_N/L).
$$
也可取 $Q=\lfloor\sqrt T/L^D\rfloor$，$D$ 充分大且固定。这里的 $1/2$ 指有理逼近的分母指数。它不改变原始素数分布水平，也没有把[次弧均方](adaptive.md)中的 $.249$ 换成 $1/2$。

## 2. 混合采样不等式

令 $\mathcal H_R$ 为 $R\le q<2R$ 上所有既约分数，允许删去任意一些点。取 $A<a\le2A$ 上的复向量 $b_a$，$1\le D\le T^2$，任意实数 $\xi$。有
$$
 \sum_{\alpha\in\mathcal H_R}\ \sum_{|k|\le D}
 \left\|\sum_a b_a a^{i\xi} e(\alpha a+k\log a/8)\right\|^2
 \ll (A+DR^2L)\sum_a\|b_a\|^2. \tag{5}
$$
$\xi$ 吸收入系数，不影响范数。先在长度 $V$ 的整数区间内只对 $\alpha$ 求和。两点圆距至少 $1/(4R^2)$。对偶矩阵的 Gram 元为有限几何和，绝对值至多 $\min(V+1,1/(2\|\alpha-\alpha'\|))$，对角取 $V+1$。按间距排序，绝对行和为 $O(V+1+R^2 L)$。用 $2|xy|\le |x|^2+|y|^2$ 再作有限维对偶得到同量级的平方范数界，向量可逐坐标相加。

在单位圆上把 $x_a=(\log a)/8$ 附近半径 $1/(8D)$ 的区间指示乘以 $4D$，所得核质量为 1，在 $|k|\le D$ 的 Fourier 系数模长有绝对正常数下界。将点质量 $b_a e(\alpha a)$ 与该核卷积，再作 Parseval。固定圆上位置 $x$，参与的 $a$ 位于至多两个长度 $O(A/D)$ 的区间。对两个区间分别用上一段，平方合并只付常数。再对 $x$ 积分，每个 $a$ 的核平方积分等于 $4D$，得到 (5)。同一论证可取任意平移的 $k$ 窗口。

## 3. 单位群误差直接作用于加法采样

在矩形 $A<a\le2A,\ p\in I\subset[P,2P]$ 上，$A,P\gg X,\ AP\le T$，先固定低或高标签，$b_a$ 取对应向量。定义
$$
 V_{q,h}(t)=\sum_a b_a a^{it} e(ha/q),\qquad h\in(\mathbb Z/q)^\times .
$$
对 $y=ap/(AP)$ 定义与[基础笔记式 (2)](polynomial.md)之前相同的测度 $m_h$，**离散项只计 $p\nmid q$**，连续项不变。于是
$$
 (AP)^{it}\int y^{it}dm_h
 = \sum_{p\in I,\ p\nmid q}(\log p)p^{it}V_{q,hp}(t)
 -\frac{\int_I x^{it}dx}{\varphi(q)}
       \sum_{r\bmod q}^{*}V_{q,hr}(t).
$$
右侧是有限交换群上的卷积，主特征投影恰为第二项。各特征值就是 (P) 左侧的有符号误差，或采用共轭特征时的同一误差。包括 $q=1$。因此
$$
 \sum_h^*\left\|\int y^{it}dm_h\right\|^2
 \ll P L^{C}\sum_h^*\|V_{q,h}(t)\|^2. \tag{6}
$$
这里不用给非单位 $a$ 另付重数，也不要求 $q<P$。本步骤用到了上限为 $Q$ 的 (P)，不能从仅对 $q<X$ 的版本推出。

## 4. 从矩变到弧上能量

在 $R\le q<2R,\ q\le Q$ 内取 $D=\max(1,APQ/(RT))$，$s=AP\beta$。放大每条积分至 $|s|\le D$。将测度先用[基础笔记第 3 节](polynomial.md)的半整数平滑截断乘上 $b(\log y)$，定义 $v_{h,k}=\int e(k\log y/8)b(\log y)\,dm_h$。令 $D\le K\le T^4$。展开 $b$ 至 $T^5$，每个平移由 (5)、(6) 处理并用二范数三角不等式合并，得
$$
 \sum_{q,h}^*\sum_{|k|\le K}\|v_{h,k}\|^2
 \ll P L^C(A+KR^2)\sum_a\|b_a\|^2+T^{-2}. \tag{7}
$$
这里 (5) 里的频移来自 $b$ 的 Fourier 下标，(6) 的 $t$ 等于两下标之和乘 $2\pi/8$，在 $T^8$ 以内。逐分子总变差 $\ll TL^2$，截断尾系数绝对和 $O(T^{-8})$，分子数 $O(T)$，故平方和尾足够小。

按同一周期展开 $\psi(x)e(s\exp x)$。在 $|k|\le C_0D$ 上先对 $s$ 用全实线 Plancherel，再对 $x$ 用周期正交性，得 (7) 取 $K=C_0D$ 的右端乘绝对常数。对 $K<|k|\le2K,\ K\ge C_0D$ 用一致系数界 $O_j(K^{-j})$ 和 Cauchy，平方积分至多是 (7) 在 $2K$ 的右端乘 $O_j(D K^{1-2j})$。取 $j=5$ 按二倍段将范数相加。最后一段截在 $T^4$，其后用总变差。连续参数中改回 $ax<N$ 的误差每个分子 $\ll L$，在原来的 $\beta$ 区间总平方积分 $\ll L^2$，因为原弧不交。

把 $s$ 积分除以 $AP$，再用 $\sum\|b_a\|^2\ll AL^3$，得到本矩形本分母段的平方积分
$$
 \ll L^C(A+DR^2+1)\ll L^C(T/X+Q^2).
$$
最后一步用 $DR^2\le R^2+APQR/T$。合并矩形与分母段只损失对数幂。连续项按 $\int_I$ 换元得到恰好 $\mathcal P$，证明 (1)。

## 5. 分母内恰有一个被指定的素数

$q\le Q<\sqrt T<Y$，因而 $p\mid q$ 只能是低标签。含重数在内至多有两个大于 $X$ 的素因子，因为 $X^3>Q$。记 $q=pr$，并置
$$
 B_{p;q,h}(\beta)=(\log p)\sum_{a<N/p}u_a e(ha/r+p\beta a).
$$
这是 $B$ 的第 $p$ 项。把单位 $h\bmod q$ 降至单位 $h'\bmod r$，每个原像大小为 $\varphi(q)/\varphi(r)\le p$。换元 $\eta=p\beta$ 后的宽度为 $Q/(rT)$。对固定 $p$，不同 $h'/r$ 的这些区间不交，所以
$$
 \sum_{q:\ p\mid q}\sum_h^*\int\|B_{p;q,h}\|^2d\beta
 \le (\log p)^2\int_{\mathbb T}
 \left\|\sum_{a<N/p}u_a e(a\eta)\right\|^2d\eta
 \ll TL^5/p. \tag{8}
$$
求和即得 (2)。限于 $p\mid N$ 则只有 $O(1)$ 个 $p>X$，故这些项的总平方积分 $\ll TL^5/X$，与其余函数配对可用 Cauchy 舍掉。

以下设 $p\nmid N$。在 $h'$ 的原像上 $B_{p;q,h}$ 和 $\mathcal P$ 都恒定。相位 $e(-Nh/q)$ 沿 $h=h'+jr$ 求和，若 $p\mid r$，$p$ 个提升全部允许，总和为 0。若 $p\nmid r$，只删去了一个提升，总和模长为 1。故对 $\mathcal P\cdot B_p$ 和 $B_p\cdot B_p$，比先取绝对值至少省 $1/(p-1)$。这里的意思是乘上因子至多 $1/(p-1)$。对全部 $q$ 合并时用 (8)、每个 $q$ 至多两个标签和 Cauchy，得到 $O(TL^C/X)$。

## 6. 两个不同素数下的相位投影

尚有 $q=p\ell d$ 且 $p\ne\ell$，$p,\ell>X$，$p\ell$ 与 $N$ 互素的 $B_p\cdot B_\ell$。此时 $d<X$。用中国剩余定理将 $h$ 写成 $(i,j,k)$，各为模 $p,\ell,d$ 的单位。$B_p$ 只依赖 $(j,k)$，$B_\ell$ 只依赖 $(i,k)$。对固定 $k,\beta$，相位在 $i,j$ 上分离，求和后正好得到两个投影向量的双线性点积乘一个模长为 1 的数。其中一个向量为
$$
 A_p(k,\beta)=\sum_{j\bmod\ell}^{*}
       e(-N\overline{pd}\,j/\ell)\, B_{p;q,(j,k)}(\beta).
$$
另一个 $A_\ell$ 对调 $p,\ell$。横线为在当前素数模下的乘法逆。用 Cauchy 且在有序对中交换 $p,\ell$，总交叉项绝对值受以下量控制
$$
 \mathcal D=\sum_{p,\ell,d}\sum_{k\bmod d}^{*}
  \frac{\varphi(p)}{\varphi(\ell)}
  \int_{|\beta|\le Q/(p\ell d T)}\|A_p(k,\beta)\|^2d\beta. \tag{9}
$$

按 $P<p\le2P$ 分段，换成 $\eta=p\beta$。此时积分区间与 $p$ 无关，$\varphi(p)/p\le1$。对 $1\le a\le \lfloor T/P\rfloor$ 的自然顺序建二进树，每个端点 $a<N/p$ 是 $O(L)$ 个节点的不交并。用 Cauchy 将平方移入节点，再对每个节点放宽 $p$ 的范围到整段内所有允许单位，取走 $(\log p)^2\le L^2$。固定 $r=\ell d,k,\eta$ 和节点 $I$，以 $h'(j,k)$ 表示模 $r$ 的相应单位。置
$$
 W_j=\sum_{a\in I}u_a e\big(a(h'(j,k)/r+\eta)\big).
$$
对这一个节点，$W_j$ 不再随 $p$ 改变。因 $\ell\nmid N$，$p\mapsto -N\overline{pd}\bmod\ell$ 在单位类上是置换，每个像至多有 $1+P/\ell$ 个原整数。模 $\ell$ 的加法正交性给出
$$
 \frac1{\varphi(\ell)}\sum_p
 \left\|\sum_j^*e(-N\overline{pd}\,j/\ell)W_j\right\|^2
 \le \frac{\ell}{\varphi(\ell)}(1+P/\ell)\sum_j^*\|W_j\|^2 . \tag{10}
$$
这里先把 $j=0$ 的输入补零。正交性用在变化的 **标签 $p$** 上。如果把所有余因子向量改成也随 $p$ 任意变化，本步就失效。

每个 $r\le Q/X<X^2$ 至多含一个素数 $\ell>X$。合并 $(j,k)$ 即模 $r$ 的全部单位。对 $r$ 求和、对 $|\eta|\le Q/(rT)$ 积分时，这些弧再次互不相交。故每个节点的平方和积分至多 $\sum_{a\in I}\|u_a\|^2$。逐层合并，(9) 在该 $P$ 段至多
$$
 L^C(1+P/X)T/P\ll TL^C/X .
$$
再按 $P$ 求和得 (3)。当 $Q<X^2$ 时根本没有不同素数交叉项。允许 $X^2\le Q<\sqrt{T/2}$ 才需要 (9)、(10)。

## 7. 结论的边界

本推导在 $Q$ 接近平方根时把大部分单位群误差放在 $Q^2$ 项，不能取 $Q\asymp\sqrt T$ 后宣称误差小于主项。该处要控制许多特征和频率共同作用的反射内积。即使 $Q=\sqrt T/L^D$，大弧总测度也至多 $2Q^2/T$，趋于零。对 $Q$ 的扩大没有通过面积覆盖消灭次弧。式 (8)–(10) 只处理整除分母的标签，不给一般素数对的相关性。条件 (P) 未在本项目中证明。
