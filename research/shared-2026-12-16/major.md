# 共享余因子向量在大弧上的逐偶数下界

2026 年 12 月 16 日。候选推导，待独立审查。下界保留低标签、混合项和高标签。这里不使用零点假设、反射归约或上一轮的四次矩候选。

## 1. 要估计的量

令 $N$ 为充分大的偶数，$L=\log N$，$X=N^{.249}$，$Y=N^{.502}$，
$z=N^{.001/\lceil\sqrt L\rceil}$，$D_X(a)=\sum_{d\mid a,\ d\le X}\mu(d)$。令
$\mathcal A=\{a>X:\mu^2(a)=1,\ P^-(a)>z\}$。取实欧氏空间中任意向量 $u_a,v_a$，范数均至多 $|D_X(a)|$，维数、取值均可依赖目标 $N$。定义
$$
 f(n)=\sum_{\substack{ap=n,\ a\in\mathcal A,\ p>X\ {\rm prime}\\p\nmid a}}
 (\log p)\big(1_{p\le Y}u_a+1_{p>Y}v_a\big),\qquad
 F(\alpha)=\sum_{n<N} f(n)e(\alpha n),\quad e(t)=\exp(2\pi i t).
$$
复化后的点积按双线性延拓，范数按 Hermitian 范数。取固定单位向量 $w_0$、各自的单位向量 $w_a$ 并置 $u_a=D_X(a)w_0,\ v_a=|D_X(a)|w_a$，即为有限半正定模型的向量版本。取实一维且 $w_0=1$ 可恢复所有共享符号。真实权再取 $v_a=D_X(a)$。这是因为 $D_X(ap)=D_X(a)$，$1<a\le X$ 时 $D_X(a)=0$，$a=1$ 不在合数权中。

固定 $B>0$，$Q=L^B$。在单位圆上，$\mathfrak M$ 是所有既约 $h/q$，$q\le Q$ 的半径 $Q/N$ 的弧的并，包含 $0/1$，每条弧取相同宽度。大 $N$ 时互不相交。设
$$
 \mathcal R_E=\int_E F(\alpha)\cdot F(\alpha)e(-N\alpha)\,d\alpha,\qquad
 S_N=N\mathfrak S(N).
$$
其中 $\mathfrak S(N)=\prod_{\ell\mid N}(1+1/(\ell-1))\prod_{\ell\nmid N}(1-1/(\ell-1)^2)$，乘积指标均为素数。候选结论为
$$
 \boxed{\mathcal R_{\mathfrak M}\ \ge\
 -O_B\left(\frac{S_N}{(\log z)^2}\right)
 =-O_B(S_N/L).} \tag{1}
$$
大弧和其补集都关于 $\alpha\mapsto-\alpha$ 对称，积分为实数。常数不随向量、维数、$N$ 改变。由于 $\log z\sim .001\sqrt L$，不能把这一渐近估计用于本轮有限样本。

## 2. 二倍区间内的绝对质量

先证对所有 $U>0,\ z\ge3,\ X\ge1$ 有
$$
 \sum_{\substack{U<a\le2U,\ a>1\\\mu^2(a)=1,\ P^-(a)>z}}\frac{|D_X(a)|}{a}
 \ll \frac1{\log z}. \tag{2}
$$

**粗数计数。** 对 $V\ge w\ge3$，不含小于 $w$ 的素因子的 $n\le V$ 至多 $O(V/\log w)$ 个。以下给出所用上筛的细节。取 $D=\lfloor w^{1/6}\rfloor$，
$J=\sum_{m\le D}\mu^2(m)/\varphi(m)$，令
$$
 y_m=\mu(m)/(\varphi(m)J),\qquad
 \lambda_d=d\sum_{d\mid m,\ m\le D}\mu(m/d)y_m.
$$
则 $\lambda_1=1,\ |\lambda_d|\le d$，且 $\sum_{d\le D,\ t\mid d}\lambda_d/d=y_t$。由 $(d,e)=\sum_{t\mid d,e}\varphi(t)$，
$$
 \sum_{n\le V}\left(\sum_{d\mid n,\ d\le D}\lambda_d\right)^2
 =V\sum_{t\le D}\varphi(t)y_t^2+O(D^4)=V/J+O(D^4).
$$
所筛的每个数贡献 1。由每个整数唯一分解成平方自由数乘平方，
$\sum_{n\le D}1/n\le\zeta(2)\sum_{m\le D}\mu^2(m)/m\le\zeta(2)J$，故 $J\gg\log w$，小 $w$ 调常数。于是任意二倍区间内、最小素因子至少 $w$ 且大于 1 的整数倒数和 $\ll1/\log w$。右端小于 $w$ 时为空。

**约数配对。** 固定 $a$，令 $r=P^-(a)$。平方自由保证
$$
 D_X(a)=\sum_{\substack{d\mid a/r\\d\le X<rd}}\mu(d). \tag{3}
$$
把每个留下的项写成 $a=rdk$。$d=1$ 或 $k=1$ 时，每个 $a$ 至多两项，合计由粗数计数给出 $O(1/\log z)$。其余 $d,k>1$。给定 $r,d$，$k$ 在 $(U/(rd),2U/(rd)]$ 中且 $P^-(k)>r$，故其倒数和 $\ll1/\log r$。给定 $r$，$d$ 在 $(X/r,X]$ 中且 $P^-(d)>r$，分成 $O(1+\log r)$ 个二倍区间，其倒数和 $\ll1$。取绝对值后丢去其余互素和平方自由要求，只会增大上界。最后
$$
 \sum_{r>z,\ r\ {\rm prime}}1/(r\log r)
 \ll \sum_{j\ge0}(\log z+j\log2)^{-2}\ll 1/\log z,
$$
其中每段素数个数的上界也由粗数计数给出。式 (2) 得证。这一步使用真权的绝对值上限，若把它直接放宽到 $\tau(a)$，配对节省就会丢失。

## 3. 对低标签和高标签同时作主项替换

对 $0<t<N$ 写
$$
 H(t)=\sum_{\substack{a\in\mathcal A\\a<t/X}}u_a/a+
       \sum_{\substack{a\in\mathcal A\\a<t/Y}}(v_a-u_a)/a,\qquad
 W(\beta)=\int_0^N H(t)e(\beta t)\,dt.
$$
第二项含有减去的低标签。它保证在 $p>Y$ 的位置恰好使用 $v_a$。端点取值对连续积分无影响。根据 (2)，$\|H\|_\infty\ll L/\log z$。

若 $\alpha=h/q+\beta\in\mathfrak M$，则对每个固定 $J_0>0$，
$$
 F(\alpha)=\frac{\mu(q)}{\varphi(q)} W(\beta)+O_{B,J_0}(NL^{-J_0}). \tag{4}
$$
误差按向量范数计。先放开 $p\nmid a$，增加项的范数总和至多
$\ll_\epsilon L N^\epsilon \sum_{p>X} N/p^2\ll_\epsilon L N^{1+\epsilon}/X$，由约数函数的标准逐点界，取 $\epsilon<.249$。也可用 $\tau(pb)\le2\tau(b)$ 和调和和直接得到 $O(NL^2/X)$。

对每个非空内层区间 $P<p<N/a$，$P=X$ 或 $Y$。对充分大的 $N$ 有 $q\le Q<z$，故 $(a,q)=1$，且所用素数均与 $q$ 互素。对每个既约剩余类应用 R. C. Vaughan, *The Bombieri–Vinogradov Theorem* 的 Siegel–Walfisz 定理。对 $P\le x\le N/a$，$\log x\ge .249L$，可取模数指数 $B+1$，删去高次幂至多损失 $O(\sqrt x\log^2 x)$。部分求和的相位变差至多 $2\pi Q$。合并不超过 $Q$ 个类后，在任意固定对数精度下得到
$$
 \sum_{P<p<N/a}(\log p)e(\alpha ap)
 =\frac{c_q(ha)}{\varphi(q)a}\int_{aP}^N e(\beta t)\,dt
 +O_{B,J_1}\big((N/a)L^{-J_1}\big).
$$
右端若为素数，开闭端点的 $O(L)$ 由同一误差吸收。$c_q(ha)=\mu(q)$ 来自互素性。按两条下截线分开求和，由 (2) 有 $\sum_{a\in\mathcal A,\ a<N}|D_X(a)|/a\ll L/\log z$。放大 $J_1$ 即得 (4)。这里没有把含任意向量的余因子本身作等分布假设。

## 4. 保留截断级数的符号

把 (4) 代入积分。总弧长 $\ll Q^3/N$，$\|W\|\ll NL$，可以先任取 $A$ 再增大 $J_0$，得到
$$
 \mathcal R_{\mathfrak M}=\mathfrak S_Q(N)
 \int_{-Q/N}^{Q/N}W(\beta)\cdot W(\beta)e(-N\beta)\,d\beta
 +O_{A,B}(N L^{-A}),\qquad
 \mathfrak S_Q(N)=\sum_{q\le Q}\frac{\mu(q)^2c_q(N)}{\varphi(q)^2}. \tag{5}
$$
对偶数 $N$，平方自由 $q=de$ 唯一分成 $d\mid\operatorname{rad}N$ 和 $(e,N)=1$。于是
$$
 \mathfrak S_Q(N)=
 \sum_{\substack{d\mid\operatorname{rad}N\\d\le Q}}\frac1{\varphi(d)}
 \sum_{\substack{e\le Q/d\\(e,N)=1}}\frac{\mu(e)}{\varphi(e)^2}.
$$
内和中 $e>1$ 各项的绝对值和至多
$\prod_{\ell\ge3,\ \ell\ {\rm prime}}(1+(\ell-1)^{-2})-1
\le\exp(\pi^2/24)-1<1$。故内和介于两个绝对正常数之间。全乘积中 $\prod_{\ell\nmid N}(1-1/(\ell-1)^2)$ 也有绝对正下界。因此
$$
 0<c\le\mathfrak S_Q(N)\le C\mathfrak S(N).
$$
这里只用比较，不要求固定 $B$ 时截断尾对所有偶数一致为小量。

## 5. 以中点为中心的奇部

令 $H_o(t)=(H(t)-H(N-t))/2$。式 (2) 逐段应用于 $t/X$ 与 $(N-t)/X$ 之间的区间，以及分母为 $Y$ 的同类区间，给出
$$
 \|H_o(t)\|\ll (1+|\log(t/(N-t))|)/\log z,\qquad
 \int_0^N\|H_o(t)\|^2dt\ll N/(\log z)^2. \tag{6}
$$
后一积分在端点收敛，换元 $s=t/N$ 后可用 $\int_0^1\log^2 s\,ds=2$。写
$e(-N\beta/2)W(\beta)=U(\beta)+iV(\beta)$，$U,V$ 为实向量。实部只来自 $H$ 绕中点的偶部，虚部只来自奇部，因此式 (5) 的积分为
$$
 \int_{-Q/N}^{Q/N}\big(\|U(\beta)\|^2-\|V(\beta)\|^2\big)\,d\beta
 \ \ge\ -\int_{\mathbb R}\|V(\beta)\|^2\,d\beta
 =-\int_0^N\|H_o(t)\|^2\,dt .
$$
最后是把奇部平移至中心、补零后的 Plancherel 恒等式，逐坐标相加不会增加维数因子。结合 (5)、(6) 即得 (1)。不必估计偶部与常数的交叉项，也不必延长原有的整个截断积分。

## 6. 尚缺什么

取 $\mathfrak m$ 为补弧。对真实权，若有固定 $\delta>0$，所有充分大偶数上 $\mathcal R_{\mathfrak m}\ge-(1-\delta)S_N$，结合 (1) 和反射归约候选即可得到 $G(N)>0$。若对全部单位向量同时证明该界，则能控制更强的半正定放松。没有得到这两种次弧下界。真实权另有逐行消去的候选一致估计，若成立则它本身的大弧甚至为任意对数节省。本页的增量在于允许随 $N$ 选共享向量、包含所有混合项，并保留大弧下界。
