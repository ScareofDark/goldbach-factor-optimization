# 一个交替频率和两个平均量

2026 年 12 月 17 日，候选推导，待独立审查。固定偶数 $N$，记 $L=\log N$，$f(n)=1_{\{1\le n<N,\ n\text{ 素数}\}}\log n$，$G=\sum_n f(n)f(N-n)$，$D_0=\sum_n f(n)^2$，$\mathfrak S=\mathfrak S(N)$ 为通常的 Goldbach 奇异级数。取 $Q=N/H$，$1\le H\le L^A$，$A>0$ 固定。记 $\mathbb E_Q$ 为在 $Q<q\le 2Q$ 的所有整数上的平均，允许 $Q$ 非整数。全文没有对 $N$ 取平均。

与[上一轮的逐行公式](../phase-2026-12-17/nodes.md)相比，这里改变了取样和权。用全部整数模数、未筛的原始素数权、每行一个交替频率。只有在对模数平均后才能校正额外配对。此处不主张对任意一个模数或任意删行有相同渐近式。

## 1. 交替权的两个恒等式

对 $0\le a<2q$ 定义
$$
 X_a=\sum_{t\in\mathbb Z}(-1)^t f(a+2qt),\quad
 b=N-a\bmod 2q,\quad c_a=(N-a-b)/(2q),\quad
 (JX)_a=(-1)^{c_a}X_b .
$$
取 $b$ 的最小非负代表元。$J$ 是实对称的等距对合。写
$$
 D_q=\|X\|^2,\quad T_q=\langle X,JX\rangle,\quad
 E_q^-=\|(X-JX)/2\|^2=(D_q-T_q)/2 .
$$
令 $F(m)=\sum_n f(n)f(m-n)$，$R(m)=\sum_n f(n)f(n-m)$。直接展开有
$$
 T_q=G+\sum_{r\ge1}(-1)^r\{F(N+2rq)+F(N-2rq)\},\qquad
 D_q=D_0+2\sum_{r\ge1}(-1)^r R(2rq). \tag{1}
$$
因为 $n+n'-N=2q(t+t'-c_a)$，指数相差 $2c_a$。差的情形用 $t-t'$ 与 $t+t'$ 同奇偶。$F$ 的两个加数都限制在 $[1,N)$，尤其 $F(N+2rq)$ 不能直接换成没有上端限制的表示数。

## 2. 先固定非零的位移倍数

给偶数 $h=N$ 或 $0$ 定义乘性系数 $g_h$，只在奇平方自由数上非零，$g_h(1)=1$，奇素数处取
$$
 g_h(p)=\begin{cases}1/(p-1)&p\mid h,\\-1/(p-1)^2&p\nmid h.\end{cases}
 \qquad s_h(r)=2\sum_{d\mid r}g_h(d).
$$
这里每个素数都整除 0。对 $1\le r\le H/2$，$F(N\pm2rq)$ 的两种选择分别满足
$$
 \mathbb E_Q F(N\pm2rq)
 = s_N(r)\int_1^2(N-2rQ u)_+\,du+O_{A,B}(NL^{-B}),\tag{2}
$$
$R(2rq)$ 同样满足 (2)，把 $s_N$ 改为 $s_0$。$B$ 可取任意固定正数。更大 $r$ 的项为零。

证明时先对 $q$ 求和。以正号为例，每一对 $(p,p')$ 贡献一次的条件是
$$
 p+p'\equiv N\bmod 2r,\qquad 2rQ<p+p'-N\le 4rQ.
$$
负号的带状区域用 $N-p-p'$，差的区域用 $p-p'$。区域在 $[0,N]^2$ 内的面积均为 $2rQ\int_1^2(N-2rQu)_+du$，这是以和或差为坐标逐段积分。令 $m=2r$。含有素数整除 $m$ 的配对在求和层至多花 $O(NL^3)$，除以 $Q$ 后可忽略。其余配对在模 $m$ 的每个既约类对上有质量
$$
 \text{面积}/\varphi(m)^2+O_{A,C}(N^2L^{-C}).
$$
具体用R. C. Vaughan, *The Bombieri–Vinogradov Theorem*的 Siegel–Walfisz。端点 $x\in[\sqrt N,N]$ 可用指数 $A+1$ 的模数范围，较小端点用平凡界。去掉高次素数幂、选开闭端点都在误差内。先对第二变量的截段应用，再对第一变量用截段长度作分部求和，长度和总变差均 $O(N)$。既约类对数至多 $m$。取 $C$ 足够大吸收 $m$、$N/Q$ 和后面的 $r$ 求和。平均分母 $\lfloor2Q\rfloor-\lfloor Q\rfloor=Q+O(1)$ 的替换同样只产生多项对数误差。

最后，$m$ 乘可用既约类对数再除 $\varphi(m)^2$，按中国剩余定理在 $p^a\Vert m$ 的贡献为 $p(p-\nu_p)/(p-1)^2$，其中 $\nu_p=1$ 若 $p\mid h$，否则为 2。素数 2 贡献 2，奇素数贡献 $1+g_h(p)$，这给出 (2)。此处没有对二素数的单一移位假设等分布。

## 3. 交替三角和

记 $\operatorname{dist}(x,2\mathbb Z)$ 为到最近偶整数的距离，令
$$
 W(x)=1-\operatorname{dist}(x,2\mathbb Z)/x\quad(x>0).
$$
有 $0\le W\le1$，$x\le1$ 时 $W=0$。并且
$$
 2\sum_{j\ge1}(-1)^{j+1}(1-j/x)_+=W(x).
$$
乘以 $x$ 后两侧在每个整数间都是线性的，在整数点把相邻两项配对即可验证。因 $d$ 为奇数，$(-1)^{dj}=(-1)^j$。令
$$
 B_h(H)=2\int_1^2 \sum_{d\ge1}g_h(d)\,W\left(\frac{H}{2du}\right)du .
$$
实际仅 $d<H/2$ 出现。代入 (1)–(2)，并在 (2) 中先增大 $B$，得
$$
 \boxed{\mathbb E_Q T_q=G-NB_N(H)+O_{A,B}(NL^{-B}),\quad
 \mathbb E_Q D_q=D_0-NB_0(H)+O_{A,B}(NL^{-B}).}\tag{3}
$$
两个等式的主项不同。$B_0$ 用于平方范数，$B_N$ 用于反射。$H\le2$ 时两个修正都是零，与支集直接对应。

## 4. 对所有偶数统一保留的比例

当 $H\ge L^6$ 时，候选界为
$$
 |B_N(H)-\mathfrak S|\le(e^{e^2-12}+o(1))\mathfrak S < .010\,\mathfrak S.\tag{4}
$$
误差对 $N$ 一致。不能只把每个固定 $N$ 上的级数收敛当成一致估计。证明如下。由 $\mathfrak S=2\sum g_N(d)$，对 $0<t<1$，
$$
 \left|1-B_N(H)/\mathfrak S\right|
 \le (4/H)^t\prod_{p>2}\frac{1+|g_N(p)|p^t}{1+g_N(p)} .
$$
这是 $1-W(x)\le\min(1,1/x)$ 的直接结果。取 $t=2/\log L$。不整除 $N$ 的素数部分的对数上界为 $1+o(1)$。确实可将这些正因子补至所有奇素数，$t\le1/2$ 时由可和级数控制，极限对数至多 $\sum_{p>2}2/(p(p-2))\le1$，最后用所有奇数的望远镜和。

对 $p\mid N$，该因子等于 $1+(p^t-1)/p$。在 $p\le L$ 上用凸性，
$$
 \sum_{p\le L}\frac{p^t-1}{p}\le
 \frac{e^2-1}{\log L}\sum_{p\le L}\frac{\log p}{p}=e^2-1+o(1)
$$
由素数定理和部分求和。更大素因子至多 $L/\log L$ 个，每项至多 $L^{t-1}=e^2/L$。连同 $(4/H)^t$ 即得 (4)。同理 $H\ge L^{A_0}$ 时，固定 $v>0$ 可将上界写成 $\exp(e^v-vA_0)+o(1)$。没有把这个固定常数误差写成随 $N$ 消失的量。

## 5. 真正未解的条件

由 (3) 和 $2E_q^-=D_q-T_q$，取 $H=L^6$，若每个充分大的偶数满足
$$
 \boxed{2\mathbb E_Q E_q^-\le D_0-N B_0(H)+.98\,N\mathfrak S,}\tag{5}
$$
则 $G\ge(.01-o(1))N\mathfrak S$。也可使用精确有限和 $B_N$ 代替保守常数。**(5) 未证。** 这是反对称分量的上界问题。仅有总能量渐近并不能排除 $G=0$。参见[最简分数](primitive.md)和[删对检验](stress.md)。
