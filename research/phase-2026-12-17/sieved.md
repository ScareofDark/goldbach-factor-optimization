# 双侧粗筛后对每个偶数投影，恢复完整奇异级数

2026 年 12 月 17 日。候选推导。这里在[两层展开](lift.md)上改用筛后行均值。只用普通素数定理、Mertens 素数倒数和及 Bombieri–Vinogradov，不涉及 (P)。控制哪部分相关、还缺哪部分，在第 5 节区分。

## 1. 行与主张

沿用 $N,L=\log N,R=\sqrt N,\mathcal P$ 和 $a,b,c_a$，$N$ 为充分大偶数。令
$$
 z=\exp(\sqrt L),\quad W=\prod_{p\le z}p,\quad
 w=\prod_{p\le z}(1-1/p),\quad
 \nu_p=1_{p\mid N}+2\cdot 1_{p\nmid N},\quad V=\prod_{p\le z}(1-\nu_p/p).
$$
则 $\mathfrak S_z=V/w^2$ 为截断的 Goldbach 奇异级数。记 $\mathfrak S=\mathfrak S(N)$。由 $p>z$ 上的因子逐项估计，
$$
 \mathfrak S_z/\mathfrak S=1+O((1+L)/z),\qquad
 w\asymp 1/\sqrt L,\qquad V\gg 1/L.
$$
此处对 $p\mid N$ 的尾用至多 $O(L)$ 个不同素因子，其余尾用 $\sum_{n>z}n^{-2}$。$w$ 的量级由 Mertens 素数倒数和与绝对收敛的平方尾部给出，亦可只保留多项对数界。

置
$$
 I(n)=1_{1\le n<N}\,1_{(n(N-n),W)=1},\qquad
 g(n)=1_{n\ {\rm prime}}(\log n) I(n)
$$
并约定 $g$ 在其余位置为零。固定辅助素数 $\ell$。第 $a$ 行定义
$$
 S_a=\sum_{n\equiv a\bmod\ell} I(n),\quad
 M_a=\sum_{n\equiv a\bmod\ell} g(n),\quad
 \mu_a=M_a/S_a,\quad h(n)=g(n)-\mu_a I(n).
$$
充分大时 $S_a>0$。$h$ 随 $\ell$ 变化。由 $n\mapsto N-n$ 的双射，$S_a=S_b$。对**每个** $\ell$ 选任意行集 $A_\ell$，选择可以依赖 $N$、素数表和全部行。对每个固定 $D>0$，候选结论为
$$
 \mathbb E_\ell\sum_{a\in A_\ell}\frac{M_aM_b}{S_a}
 =N\mathfrak S\,\mathbb E_\ell\frac{|A_\ell|}{\ell}+O_D(N L^{-D}).\tag{1}
$$
这里平均不跨目标。实际上第 4 节给出在上确界内部先取行集、再把绝对误差平均的版本。

## 2. 每一行可用的位置数

固定 $K=\lfloor\sqrt L/10\rfloor$。每个不超过 $K+1$ 个小素因子的平方自由乘积 $d\mid W$ 都 $\le N^{.12}$，且 $(d,\ell)=1$。记 $\nu(d)=\prod_{p\mid d}\nu_p$。在第 $a$ 行，$d\mid n(N-n)$ 的个数为
$$
 \frac N\ell\,\frac{\nu(d)}d+O(\nu(d)).
$$
这是在模 $d\ell$ 上恰有 $\nu(d)$ 个解类的计数，含 $n=0,N$ 的端点差在误差内。按小素因子个数截断容斥，在 $K,K+1$ 两层分别得上下界。误差和 $\ll\sum_{d\le N^{.12}}\tau(d)\ll N^{.12} L$。乘积主项的尾由
$$
 \sum_{j\ge K}\frac{(2\sum_{p\le z}1/p)^j}{j!}
 \ll \exp(-c\sqrt L\log L)
$$
控制。确实分子底数 $O(\log L)$，从 $K$ 起相邻项比小于 $1/2$，再用 $K!\ge(K/e)^K$。于是对所有 $a,\ell$ 和任意固定 $D$，
$$
 S_a=(NV/\ell)(1+O_D(L^{-D})).\tag{2}
$$
此处先加大 $D$ 吸收 $1/V$。不需要把 $W$ 当作可直接使用的小模数。

## 3. 筛后素数总质量

记 $M=\sum_n g(n)$。对素数 $n>z$，筛选仅要求 $N-n$ 无小素因子。若 $p\le z$ 且 $p\mid N$，则自动有 $p\nmid N-n$。于是容斥只需 $(d,N)=1$ 的模数，剩余类为 $N\bmod d$。在两层 Bonferroni 截断中，仍只需 $d\le N^{.12}$。对每个固定 $D$，
$$
 \sum_{\substack{d\le N^{.12}\\(d,N)=1}}
 \left|\sum_{\substack{z<p<N\\ p\equiv N\bmod d}}\log p-\frac N{\varphi(d)}\right|
 \ll_D NL^{-D}.
$$
用R. C. Vaughan, *The Bombieri–Vinogradov Theorem*的最大既约剩余类版本，删去高次素数幂、$p\le z$ 及端点的总代价用 $O(N^{.12}(\sqrt N L^2+zL))$ 即可。主项容斥尾与第 2 节相同，用 $1/(p-1)\le2/p$。所以
$$
 M=N\!\prod_{\substack{p\le z\\p\nmid N}}\left(1-\frac1{p-1}\right)+O_D(NL^{-D})
 =N V/w+O_D(NL^{-D}).\tag{3}
$$
第二个等号在 $p\mid N$ 时对应局部比值 1，其余为 $(p-2)/(p-1)$。

## 4. 对任意行集的平均绝对误差

对 $g$ 重用[两层展开第 2 节](lift.md)的大筛。$g$ 与 $\ell$ 无关，$\sum g^2\ll NL$。得
$$
 D_\ell=\ell^{-1}\sum_a(M_a-M/\ell)^2,\qquad
 \mathbb E_\ell D_\ell\ll R L^3 .
$$
令 $d_a=M_a-M/\ell$。逐行展开并先取绝对值得
$$
 \frac1\ell\sum_a|M_aM_b-M^2/\ell^2|
 \le 2(M/\ell)\sqrt{D_\ell}+D_\ell .
$$
用 (2)，$\ell/S_a\ll L$，故平均后
$$
 \mathbb E_\ell\sum_a
 \frac{|M_aM_b-M^2/\ell^2|}{S_a}\ll N^{3/4} L^{5/2}+\sqrt N L^4 .
$$
再用 (2)–(3)，$M^2/(NV)=N\mathfrak S_z+O_D(N L^{-D})$，代入所有行可得
$$
 \boxed{\mathbb E_\ell \sum_a
    \left|\frac{M_aM_b}{S_a}-\frac{N\mathfrak S}{\ell}\right|
    \ll_D N L^{-D}.}\tag{4}
$$
这推出 (1)，还允许行权为看完数据后选定的任意模长不超过 1 的复数。这里并未对每一行的真实素数对数作等分布假设。

## 5. 精确剩余量

固定 $\ell$ 和行 $a$。有逐行恒等式
$$
 \sum_{n\equiv a\bmod\ell}g(n)g(N-n)
 =\frac{M_aM_b}{S_a}+B_a,\qquad
 B_a=\sum_{n\equiv a\bmod\ell} h(n)h(N-n).
$$
因为 $I(N-n)=I(n)$ 且 $\sum_{n\equiv a}h(n)=0$，两个交叉项正好为零。补零到 $\ell$ 个高位后，设 $Z_a(s)=\sum_{t=0}^{\ell-1}h(a+\ell t)e(st/\ell)$，则
$$
 B_a=\ell^{-1}\sum_{s\ne0}Z_a(s)Z_b(s)e(-s c_a/\ell).
$$
平均后取全部行，漏掉的素数对至少一端不超过 $z$，总量至多 $2zL^2$。因此对每个固定 $D>0$，
$$
 \boxed{G(N)=N\mathfrak S(N)+\mathbb E_\ell\sum_a B_a+O_D(NL^{-D}).}\tag{5}
$$
取[长关系行](lift.md) $A_\ell(H)$，$H=\lfloor N^{1/4}/L^B\rfloor$，$B$ 可随所需精度加大。每个非中点素数对被删频率 $\ll H^2L/R$，中点代价 $\le L^2$。由 $G\le L\sum f\ll NL$，删掉总量 $\ll N L^{2-2B}+L^2$。低位主项损失 $\ll N\mathfrak S L^{-2B}$。故对任意给定 $D$，取 $B>D+4$，(5) 中的 $\sum_a B_a$ 可只留 $A_\ell(H)$。此时 $a,b$ 非零，$i=sa,j=sb$ 化为[本原相位配对](lift.md)式 (4)，两坐标之间没有高度 $\le H$ 的非零整数关系。

若只要求正下界，也可取 $H=\lfloor c N^{1/4}\rfloor$，固定 $0<c<1/2$。由每模最多 $(2H+1)^2-1$ 个坏行和非负性，
$$
 G(N)\ge(1-4c^2-o(1))N\mathfrak S+
         \mathbb E_\ell\sum_{a\in A_\ell(H)}B_a . \tag{6}
$$
例如 $c=1/4$ 时，若能逐个偶数证明这些行的平均相关至少为 $-.74N\mathfrak S$，就有固定正余量。**此处的 $.74$ 是未证的充分条件。** 若 $G(N)=0$，每行 $B_a$ 都恰为 $-M_aM_b/S_a$，因此仅用低位均匀性无法跨过最后一步。取全部行后，也不能把 (5) 里的两个相同均值项误作两个独立的正主项。

## 6. 同一主项并不能阻止删对，行中心化也不能隐藏秩障碍

取[同阶秩构造](rank.md)的 $N=N_j$ 和 $\Delta$，令 $g'=g+I\Delta$，$M',M'_a,h'$ 为相应的量。对这些目标，当前配对中被 $I$ 排除的只可能有一端为 $\le z$ 的素数，至多 $2z$ 个位置。过去各阶段总计至多 $B_0<N^{1/4}$ 个位置。因此
$$
 \|(1-I)\Delta\|_F\le L\sqrt{2z+B_0}=o(N^{1/4}).
$$
这里向量按任一个 $\ell$ 排成矩阵。由 (1) 的同阶秩构造，即[该页式 (1)](rank.md)，对任何一个辅助素数，用全一向量放在两侧得
$$
 |M'-M|\le \ell\|D_\ell\|_{\rm op}+L(2z+B_0)
 \ll N^{3/4}\sqrt{\mathfrak S}+L(2z+B_0).
$$
于是 (3) 对 $M'$ 保持任意对数精度，(4) 对 $M'_a$ 同样成立，因为替换后的权仍与 $\ell$ 无关且平方和 $\ll NL$。该权在每个目标上没有任何表示，故每一个新 $B'_a$ **精确**等于 $-M'_aM'_b/S_a$。原权与扰动权通过了同样的筛后低位测试，后者甚至同时通过[全局与局部的线性测试](barrier.md)。

令 $E_\ell$ 为 $h'-h$ 的同一矩阵排布，$D_\ell$ 仍指 $\Delta$ 的排布。因为 $\|I\Delta\|_{\rm op}\le\|D_\ell\|_{\rm op}+\|(1-I)\Delta\|_F$，行中心化扣除的矩阵 $C$ 满足
$$
 \|C\|_F^2
 =\sum_a\frac{|M'_a-M_a|^2}{S_a}
 \le\frac{\ell}{\min_a S_a}\|I\Delta\|_{\rm op}^2
 \ll LR\mathfrak S .
$$
从而 $\|E_\ell-D_\ell\|_F=o(\sqrt{N\mathfrak S})$，对全部辅助素数一致。将反射理解为 $n\mapsto N-n$ 在 $1,\ldots,N-1$ 内的置换，对其余补零位置固定不动。这是 Frobenius 等距，故
$$
 \langle E_\ell,J E_\ell\rangle_F=-G(N)+o(N\mathfrak S).
$$
对任意 $\|B\|_F\le C\sqrt{N\mathfrak S}$，若
$|\langle E_\ell,J E_\ell-B\rangle_F|\le G(N)/3$，则
$|\langle D_\ell,B\rangle_F|\ge G(N)/2$ 对充分大的序列目标成立。由[同阶秩证明](rank.md)推得 $\operatorname{rank} B\gg_C R$。同样可先投影到第 5 节的长关系行，对比例 $1-o(1)$ 的辅助素数仍得到同阶秩要求，容许误差改为 $G(N)/8$。这一步只要求中心化改变量在 Frobenius 范数中小，未假设逐行扣除不同均值会减小算子范数。

## 7. 对移位双线性检验的限制

有一个更直接的压力测试。只要 $x$ 合数，当前目标中新增的扰动不可能出现在 $N-x$，因为每个新增位置的反射搭档都是素数。于是任取 $|a_m|,|b_n|\le1$，一致地
$$
 \left|\sum_{m,n>1,\ mn<N} a_m b_n\,\Delta(N-mn)\right|
 \le B_0 L \max_{t<N}\tau(t)\ll_\varepsilon N^{1/4+\varepsilon}.
$$
加入任何模长至多 1 的联合权、区间或粗筛条件也成立。甚至可以在目标选择阶段要求 $Y>B_0^j$，使右端为 $N^{o(1)}$。这与原配对数改变 $\gg N\mathfrak S$ 同时成立。仅仅把测试中的第二列改成拟素数权时，这种双线性估计看不到新扰动。要注意 $\langle f,J\Delta\rangle=0$，改变表示数的是两侧同时替换后的二次项。对第一侧仍使用真实 $\Lambda$ 的精确恒等式、第二侧仅用正支集得到存在性的路线，这个例子本身没有给出不可能性结论。
