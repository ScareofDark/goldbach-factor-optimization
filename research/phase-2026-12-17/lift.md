# 单个偶数的两层同余展开

2026 年 12 月 17 日。候选推导。这里对每个偶数单独工作，既不使用 (P)，也不使用合数反射归约。平均只取在辅助素数上。给出一个可以被反例压力测试的具体相关量。**没有证明最后的相关下界。**

## 1. 固定目标与辅助素数

令 $N$ 为充分大偶数，$L=\log N,\ R=\sqrt N$。取奇素数集合
$$
 \mathcal P=\{\ell:R<\ell\le2R,\ \ell\nmid N\}.
$$
记 $\mathbb E_\ell$ 为在这个集合上的均匀平均。由素数定理 $|\mathcal P|\sim R/\log R$，删去的素数至多一个。只用普通素数定理，不要求任何长模数等分布结果。令 $f(n)=(\log n)1_{\{n<N,\ n\ {\rm prime}\}}$，$M=\sum f(n)$，
$$
 G(N)=\sum_{n+m=N} f(n)f(m).
$$
均取正整数和有序对。下文除素数定理给出的 $M\sim N$ 外，大筛部分也适用于实权 $0\le f(n)\le 2\log N$，只需 $M\ll N$，支集可以含合数。

固定 $\ell$，令 $a$ 取 $0,\ldots,\ell-1$，$b=b(a)$ 为 $N-a$ 的最小非负剩余，$c_a=(N-a-b)/\ell$。记
$$
 F_a(t)=f(a+\ell t),\qquad M_a=\sum_{t\bmod\ell}F_a(t),\quad
 Z_a(s)=\sum_{t\bmod\ell} F_a(t)e(st/\ell).
$$
$t$ 在 $F_a$ 中用最小非负代表元，$f(0)=0$。由于 $\ell^2>N$，两个支集整数满足 $n+m\equiv N\bmod\ell^2$ 当且仅当 $n+m=N$。所以
$$
 G(N)=\sum_{a}\sum_{t\bmod\ell}F_a(t)F_b(c_a-t)
 =\sum_a\frac{M_aM_b}{\ell}
   +\frac1\ell\sum_a\sum_{s\ne0}Z_a(s)Z_b(s)e(-sc_a/\ell). \tag{1}
$$
这里 $b$ 随 $a$ 改变，第二因子的自变量模 $\ell$ 计算。首式没有把进位 $c_a$ 舍去。第二式由加法正交性，第二项是实数，不能改为模平方。

若令 $F^0_a=F_a-M_a/\ell$，则 (1) 右侧的第二项也等于
$\sum_{a,t}F^0_a(t)F^0_b(c_a-t)$。该式是两个高位中心化向量在反射置换下的内积。全程可以保留整数，令 $f$ 为不加权素数指示，再把整个式子乘 $\ell$ 即可复验。

## 2. 任意选行的低位主项

对每个 $\ell$ 可在看见 $N$ 甚至 $f$ 后选任意行集合 $A_\ell$。以下误差对所有这些选择共同成立
$$
 \mathbb E_\ell\sum_{a\in A_\ell}\frac{M_aM_b}{\ell}
 =M^2\,\mathbb E_\ell\frac{|A_\ell|}{\ell^3}
    +O(N^{3/4}L^{3/2}). \tag{2}
$$
取全部行，误差可改为 $O(N^{1/2}L^3)$。这两个量级均小于 $N$。具体证明如下。

写 $d_a=M_a-M/\ell$。由加法正交性，
$$
 D_\ell=\sum_a d_a^2/\ell=
 \ell^{-2}\sum_{1\le h<\ell}\left|\sum_n f(n)e(hn/\ell)\right|^2.
$$
不同分数的圆距至少 $1/(4N)$。对偶几何和矩阵的绝对行和 $\ll NL$，因为第 $j$ 个邻点贡献 $O(N/j)$，对角至多 $N$。用 $2|uv|\le |u|^2+|v|^2$ 后取有限维对偶，得所有分数上的平方和 $\ll NL\sum_n f(n)^2\ll N^2L^2$。因此 $\mathbb E_\ell D_\ell\ll R L^3$。对全部行，一次项由 $\sum_a d_a=0$ 抵消，二次项由置换和 Cauchy 控制在 $D_\ell$。对任意子集，两项一次项的绝对值合计至多 $2M\sqrt{D_\ell}/\ell$。再平均即得 (2)。若用锐大筛可省对数，本页不需要。

## 3. 只保留没有短整数关系的行

对于 $a,b\ne0$，令
$$
 h_\ell(a,b)=\min_{(u,v)\in\mathbb Z^2\setminus\{0\},\ ua\equiv vb\bmod\ell}
                       \max(|u|,|v|).
$$
取整数 $H=\lfloor N^{1/4}/L^B\rfloor$，$B\ge1$ 固定。保留
$$
 A_\ell(H)=\{a:\ a b\ne0,\ h_\ell(a,b)>H\}.
$$
这个条件对互换 $a,b$ 不变。每个短向量给 $(u+v)a\equiv vN$，因 $\ell\nmid N$ 且 $2H<\ell$，至多排除一行。若 $u+v=0$ 则无解。$a=0$ 或 $b=0$ 已分别被 $(1,0),(0,1)$ 排除。故每个 $\ell$ 至多删 $O(H^2)$ 行。取 $H$ 为 $\lfloor c N^{1/4}\rfloor$ 且 $c$ 充分小，则 (2) 仍给保留行一个固定正比例的主项。反向地，由把 $(u,v)$ 放进边长 $\lfloor\sqrt{\ell}\rfloor$ 的整数正方格并对 $ua-vb$ 作抽屉原理，每行都有高度 $\le\lfloor\sqrt{\ell}\rfloor$ 的非零关系。因此这里留下的行已接近这一初等上界。

更强的是，对每个固定互补整数对 $(n,m)$，$n+m=N$，若 $n$ 的行被删，则某个短向量使 $\ell\mid un-vm$。当 $un\ne vm$ 时，$|un-vm|\le HN<N^{3/2}$，至多有两个 $>R$ 的不同素因子。遍历全部短向量，该对被删的频率至多 $O(H^2L/R)$。若 $un=vm$，对每个短向量至多有一个正整数解，因为 $(u+v)n=vN$。所有这类例外整数对的贡献合计 $\ll H^2L^2$。所以若 $G_H$ 表示 (1) 首式限制到保留行后的辅助素数平均，
$$
 0\le G-G_H\ll (H^2L/R) G+H^2 L^2 .\tag{3}
$$
对素数原权，精确关系还可加强。若 $n,m$ 是不同素数，则 $\max(|u|,|v|)\ge\max(n,m)\ge N/2$，故精确关系不可能出现。只有 $n=m=N/2$ 可能被永久排除，总代价至多 $L^2$。

## 4. 本原特征的配对

对保留行把 $s\ne0$ 换成两个非零坐标 $i=sa,\ j=sb\bmod\ell$，则 $i+j=sN\ne0$。反之每个 $i,j$ 满足 $ij(i+j)\ne0$ 都给唯一一行与频率
$$
 s=(i+j)/N,\qquad a=Ni/(i+j),\qquad b=Nj/(i+j) \quad \text{在 }\mathbb F_\ell\text{ 中}.
$$
进位仍用最小非负代表求出。置 $U_i(a)=Z_a(i/a)$。$h_\ell(a,b)=h_\ell(i,j)$，于是保留项精确为
$$
 \mathcal B_H(N)=\mathbb E_\ell\,\frac1\ell
 \sum_{\substack{i,j\bmod\ell,\ ij(i+j)\ne0\\h_\ell(i,j)>H}}
 U_i(a) U_j(b)e(-s c_a/\ell). \tag{4}
$$
每个 $(i,a)$ 恰对应一个配对坐标。$U_i$ 的意义可从乘法群 $1+\ell\mathbb F_\ell$ 看出。写 $a+\ell t=a(1+\ell t/a)\bmod\ell^2$，对该子群的非平凡特征为 $e(i t/(a\ell))$，这里 $t/a$ 表示先模 $\ell$ 相除。故 $i\ne0$ 只包含模 $\ell^2$ 的本原特征，$j$ 同理，$i+j\ne0$ 保证乘积仍本原。这个说法只需有限交换群的正交性，直接使用 $Z_a$ 也不需要选任何特征延拓。

## 5. 还缺的下界

取 $H=\lfloor N^{1/4}/L^B\rfloor$。记 $C_N=M^2\,\mathbb E_\ell \ell^{-2}$。普通素数定理及部分求和给 $C_N\sim N/2$，因为把 $\ell/R$ 放到 $[1,2]$ 后 $\int_1^2 u^{-2}du=1/2$。只用 $M\asymp N$ 和 $\ell\le2R$ 也有 $C_N\gg N$。由 (1)–(3)，
$$
 G_H=C_N+\mathcal B_H+O(N/L^{2B}+N^{3/4}L^{3/2}),\qquad
 G_H\le G. \tag{5}
$$
这里 $C_N$ 只来自低位均匀投影，并非 Hardy–Littlewood 的完整预测主项。若有某个固定 $\eta>0$，所有充分大偶数都满足 $\mathcal B_H\ge-(1-\eta)C_N$，就有 $G\gg N$。反之若 $G\gg N$ 已成立，由 (3) 对素数原权的加强及 (5)，同一类型的正余量也必须存在。这个定量判据强于只要求存在一次表示。

不能将 $U_i$ 的范数界直接视作 (4) 的下界。对一个 $\ell$，由 Parseval 和置换至多有 $|\mathcal B_{H,\ell}|\le\sum_n f(n)^2\ll NL$。而且不管选哪组辅助素数，若完全无表示，每一行的中心化相关都等于 $-M_aM_b/\ell$。平均覆盖的是相同目标的不同坐标表达，不能按彼此独立的噪声处理。直接照搬删去素数对的权重即可在无穷多个目标上使这一等式取到下端，同时保留良好的单个线性测试。后续需要能区分这类权和原始素数权的结构性输入。
