# 在两层同余矩阵上需要与边长同阶的秩

候选证明。这里加强[低秩反例](barrier.md)的秩下界，限定为[两层同余坐标](lift.md)及多项式多个预定的同类排列。没有对原始素数矩阵的普遍近似秩作结论。

## 1. 精确命题

记 $\mathfrak S(N)=2\prod_{p>2}(1-(p-1)^{-2})\prod_{p>2,\ p\mid N}(p-1)/(p-2)$。可取[前页](barrier.md)的同一类全局权 $w_p\in\{0,1,2\}$ 和一列无穷偶数 $N=N_j$，使原始有序素数对对数权 $G(N)\gg N\mathfrak S(N)$，加权表示数为零。令 $R=\sqrt N,L=\log N$，在 $1\le n<N$ 写
$$
 f(n)=1_{\{n\ {\rm prime}\}}\log n,\qquad \Delta(n)=(w_n-1)f(n),\qquad
 (J\Delta)(n)=\Delta(N-n),
$$
合数处 $\Delta=0$。按 $n=a+\ell t$ 把 $\Delta$ 放入 $\ell\times\ell$ 实矩阵 $D_\ell$，其余格子补零。用同一排布将 $J\Delta$ 写成 $B_\ell$。对于每个 $R<\ell\le 2R$ 的素数，同时有
$$
 \|D_\ell\|_{\rm op}\ll (R\mathfrak S(N))^{1/2},\qquad
 \|D_\ell\|_F=\|B_\ell\|_F\ll (N\mathfrak S(N))^{1/2},\qquad
 \langle D_\ell,B_\ell\rangle_F=-G(N). \tag{1}
$$
若用任意矩阵 $V$ 代替 $B_\ell$，满足 $\|V\|_F\le C\sqrt{N\mathfrak S(N)}$ 且
$|\langle D_\ell,V-B_\ell\rangle_F|\le G(N)/2$，必有
$$
 \operatorname{rank}V\gg_C \sqrt N .\tag{2}
$$
因为 $G(N)/2\le|\langle D_\ell,V\rangle_F|\le\|D_\ell\|_{\rm op}\sqrt{\operatorname{rank}V}\|V\|_F$。这里 $V$ 可在看到整个矩阵以后选择。矩阵边长本身至多为 $2\sqrt N$，故幂次和对数上均已到头。另有 $\|D_\ell\|_F^2\ge G(N)$，因 Cauchy 和第三个等式，故 $\|D_\ell\|_F^2/\|D_\ell\|_{\rm op}^2\gg R$。

## 2. 改进目标选择

仍取 $m$ 为不超过前一目标 $B_0$ 的素数的乘积，$Y>B_0^4$ 充分大，取 $2Y<N\le4Y,\ m\mid N$。如[前页第 2 节](barrier.md)，这些目标的 $G$ 总和至少 $Y^2/(4\varphi(m))$。另一方面
$$
 \sum_{\substack{2Y<N\le4Y\\m\mid N}}\mathfrak S(N)\ll Y/\varphi(m).
$$
确实，$\mathfrak S(m)\le m/\varphi(m)$。令 $N=mt$，新增因子为 $\prod_{p\mid t,\ p\nmid m}(1+1/(p-2))$。将乘积展开到平方自由约数 $d$，用 $t\le4Y/m$ 的倍数计数至多 $4Y/(md)$，所余乘积不超过 $\prod_{p>2}(1+1/(p(p-2)))<\infty$。两个总和相除可选 $G(N)\gg N\mathfrak S(N)$。所有新配对仍互不相交，也不碰旧阶段的素数。已出现的旧扰动位置数至多 $B_0< N^{1/4}$。

## 3. 逐行与逐列的二元上筛

考虑 $n=a+bt$，$t$ 走长度不超过 $2R$ 的整数区间，$b=1$ 或 $b=\ell$。这分别包含每一列和每一行的取值。要求 $1\le n<N$ 可先缩短区间。取 $D=\lfloor R^{1/10}\rfloor,\ z=D^{1/16}$。对每个素数 $p\le z$，因 $p\nmid b$，禁止 $p\mid n(N-n)$ 的坏类个数为 $\nu_p=1$ 若 $p\mid N$，否则为 2。$2\mid N$ 使 $\nu_p<p$。定义平方自由、素因子至多 $z$ 的数上的乘性函数
$$
 g(p)=\nu_p/p,\qquad h(p)=\nu_p/(p-\nu_p).
$$
以下除数和都限在此集合内，含 1。$J_D=\sum_{d\le D}h(d)$。全和为
$$
 J_\infty=\prod_{p\le z}(1-g(p))^{-1}
 =\prod_{p\le z}(1-1/p)^{-2}
   \left(\prod_{p\le z}\frac{1-\nu_p/p}{(1-1/p)^2}\right)^{-1}
 \gg \frac{\log^2 z}{\mathfrak S(N)}.
$$
第一乘积用调和和下界，括号内的乘积至多是 $\mathfrak S(N)$ 的绝对常数倍，遗漏的负修正因子有正的无穷乘积。全和按 $h/J_\infty$ 归一化，$\log d$ 的平均为 $\sum_{p\le z}\nu_p\log p/p\le4\log z$。最后一界由 $\lfloor \lfloor z\rfloor/p\rfloor\ge \lfloor z\rfloor/(2p)$ 与 $\sum\lfloor\lfloor z\rfloor/p\rfloor\log p\le\log(\lfloor z\rfloor!)$ 得到。由 Markov，$J_D\ge 3J_\infty/4$。

置 $y_t=\mu(t)h(t)/J_D$ 对 $t\le D$，其余为零。取
$$
 \lambda_d=g(d)^{-1}\sum_{d\mid t,\ t\le D}\mu(t/d)y_t.
$$
则 $\lambda_1=1$，$|\lambda_d|\le1/g(d)\le d$，$\sum_{t\mid d}\lambda_d g(d)=y_t$，末式对固定 $t$ 求和于其倍数 $d$。设当前整数区间有 $V$ 项。对没被筛去的 $n$，权 $(\sum_{d\mid n(N-n)}\lambda_d)^2$ 为 1。展开后按中国剩余定理，主项为
$$
 V\sum_{d,e}\lambda_d\lambda_e g([d,e])
 =V\sum_t y_t^2/h(t)=V/J_D.
$$
中间等式用 $1/g((d,e))=\sum_{t\mid(d,e)}1/h(t)$。误差不超过常数乘 $\sum_{d,e\le D}de[d,e]\ll D^6$，因为每个坏类计数误差至多 1。素数对的一端若恰是小素数则可能被筛掉，另补至多 $2z$ 项。得到每行每列中的实际素数对位置数
$$
 \ll R\mathfrak S(N)/L^2 + D^6+2z
 \ll R\mathfrak S(N)/L^2 .\tag{3}
$$
旧扰动总量即使全在一行或一列也能吸收。于是 $D_\ell$ 的支集二部图最大度 $k\ll R\mathfrak S(N)/L^2$。乘上每个位置的 $L^2$ 平方权并对所有行求和就有 (1) 的 Frobenius 界。

## 4. 不损失对数的随机符号估计

以下给出所用的有限矩阵估计。设一张无自环的简单无向图有 $d$ 个顶点、最大度 $k\ge1$。对每条无向边独立赋一个等概率符号，并乘确定的模长不超过 1 的实数。对称邻接矩阵记为 $A$。对每个整数 $m\ge1$ 有
$$
 \mathbb E\|A\|_{\rm op}^{2m}\le d\,[C\sqrt{k+m}]^{2m} .\tag{4}
$$

展开 $\mathbb E\operatorname{tr} A^{2m}$。只有每条无向边出现偶数次的闭游走能存活，且存活项在 $[0,1]$。把不同顶点按首次出现顺序标准化。每个存活形状至多用 $m$ 条边、$v\le m+1$ 个顶点。该图上一个形状的嵌入数至多 $d k^{v-1}$，因为发现新顶点时只能从前一个顶点的邻居中选。与 $r=k+m$ 个顶点的完全图比较，赋独立对称符号，记矩阵为 $A_*$。同形状嵌入数为 $r(r-1)\cdots(r-v+1)\ge r k^{v-1}$，每项期望为 1。于是
$$
 \mathbb E\|A\|_{\rm op}^{2m}\le(d/r)\mathbb E\operatorname{tr} A_*^{2m}
 \le d\,\mathbb E\|A_*\|_{\rm op}^{2m}.
$$
单位实向量 $u$ 的 $u^\top A_*u$ 是系数平方和至多 2 的独立符号和。用实球面 $1/4$ 网得 $\Pr(\|A_*\|_{\rm op}>t)\le 2\cdot9^r e^{-t^2/16}$。在充分大的 $C_1\sqrt r$ 以上，该尾界至多 $2e^{-t^2/32}$，以下用 1。积分 $2m t^{2m-1}$ 乘尾概率，得到上界 $(C_1\sqrt r)^{2m}+2\cdot32^m m!\le (C\sqrt r)^{2m}$，因 $m\le r$。这就证明 (4)。无边时可直接用零矩阵。

将每个无序配对的小端、大端分别放进两个矩阵。虽然二者相关，每一个矩阵内部的非零格子分别独立。各自除以 $L$，对矩阵 $A_0$ 用对称扩张 $\left(\begin{smallmatrix}0&A_0\\ A_0^\top&0\end{smallmatrix}\right)$。它是上述二部图，算子范数等于 $\|A_0\|_{\rm op}$。取 $m=\lceil 10\log N\rceil$，由 (4) 和 Markov，每个扩张超过 $e C\sqrt{k+m}$ 的概率至多 $4R\,N^{-20}$。对每个 $N_j$ 的至多 $2R$ 个素数、两份扩张以及所有 $j$ 取并。首个目标可充分大，故总失败概率小于 $1/8$。与[前页](barrier.md)的几项检验同时取成功事件仍有正概率。因 $m\ll R\mathfrak S(N)/L^2$，乘回 $L$ 后用三角不等式即得 (1) 的算子范数界。

## 5. 保留长关系行以后

对 $N=N_j$，选择[两层同余的行](lift.md) $A_\ell(H)$，$H=\lfloor N^{1/4}/L^B\rfloor,\ B\ge1$。令 $P_\ell$ 为保留这些行的正交投影。按[前页第 4 节](barrier.md)，扰动反射的非零乘积逐项等于真实配对的负值。由[删行界](lift.md)式 (3)，
$$
 -\mathbb E_\ell\langle P_\ell D_\ell,P_\ell B_\ell\rangle_F
 =(1-o(1))G(N).
$$
特别地，对比例 $1-o(1)$ 的 $\ell$，负内积的模长至少为 $G(N)/2$。投影不会增大两个范数，故对这些 $\ell$，在剩余行上实现误差至多 $G(N)/4$ 的同类测试仍需秩 $\gg_C\sqrt N$。这一结论保留高位进位关系，对被构造出来的扰动成立。它不否定用卷积、数论结构或非线性方法识别真实素数的可能性。
