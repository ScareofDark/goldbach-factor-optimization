# 接近目标长度的辅助素数和稀疏频率公式

候选推导，待独立审查。固定任意 $\varepsilon>0$，以下改用
$$
 L=\log N,\qquad A=3+\varepsilon,\qquad Q=N/L^A,\qquad
 \mathcal P_Q=\{\ell\text{ 素数}:Q<\ell\le2Q,\ \ell\nmid N\}.
$$
每个模数只需要 $O(L^A)$ 个预定的非零高位频率，就能逐行**精确**恢复反射内积。同时，每个模数允许平均意义下删掉一批短关系行。本页不沿用平方根模数下的逐行筛后位置渐近式。此时每行只有多项对数个位置，空行须单独处理。

## 1. 先证明稀疏公式

给定 $N,\ell$，记 $d=\lfloor(N-2)/\ell\rfloor$，$m=2d+1$，假定 $\ell>8m^2$。取
$$
 \theta_j=(j+1/2)/m,\qquad
 s_j=\lfloor\ell\theta_j+1/2\rfloor,\qquad 0\le j<m.
$$
这些整数互异且介于 1 和 $\ell-1$。存在正实数 $\lambda_j$，由 $N,\ell$ 唯一决定，满足
$$
 \sum_j\lambda_j e(k s_j/\ell)=1_{k=0}\quad (|k|\le d),\qquad
 \lambda_j=m^{-1}(1+O(m^2/\ell)).\tag{15}
$$
令 $A_0=(e(k\theta_j))_{k,j}$，$A_1=(e(k s_j/\ell))_{k,j}$。有 $A_0^{-1}=A_0^*/m$，其最大绝对行和为 1。各元素的改变量至多 $\pi d/\ell$，所以 $E=A_0^{-1}(A_1-A_0)$ 的最大绝对行和至多 $\alpha=\pi md/\ell<1/4$。方程化为 $(1+E)\lambda=\mathbf1/m$，几何级数给出每个坐标的误差至多 $\alpha/((1-\alpha)m)<1/(3m)$。因复共轭等价于反转 $k$，解的唯一性保证实性，故所有权都正。取整遇到半整数按上式向上取。

沿用[两层坐标](lift.md)的 $a,b,c_a$，对任意支于 $1,\ldots,N-1$ 的权 $h$，置
$Z_a(s)=\sum_{1\le a+\ell t<N}h(a+\ell t)e(st/\ell)$，则
$$
 \boxed{\sum_{n\equiv a\bmod\ell} h(n)h(N-n)
 =\sum_{j=0}^{m-1}\lambda_j Z_a(s_j) Z_b(s_j)e(-s_jc_a/\ell).}\tag{16}
$$
右侧展开后的每对下标 $n,n'$ 满足 $k=(n+n'-N)/\ell\in\mathbb Z$，$|k|\le d$。式 (15) 恰好保留 $k=0$。同一组频率和权能用于所有行。所有 $s_j\ne0$，故在 $ab\ne0$ 的行上保留了本原相位解释。公式可用于任意有符号权，无需素数分布假设。权为正仍允许各复相位抵消。

## 2. 全局筛选和不规则短行

采用[投影笔记](projection.md)的 $S,M,u,C,T,U_a$。全局量均与辅助素数无关，$S$ 的估计可由原平方根范围任选一模数求和得到。新范围内空行取 $B_a=0$，其他行仍用筛后中心化。设 $K=|\mathcal P_Q|\asymp Q/L$。将该笔记的采样间距换成 $1/(4Q^2)$，(11) 右侧变为 $(4Q^2+\pi N)\|v\|_2^2\le8Q^2\|v\|_2^2$。因此
$$
 \mathbb E_\ell X_\ell \ll \sqrt{QL}\|C\|_2
 \ll\sqrt{QN\mathfrak S L^3}.
$$
对纠正项 $Y_\ell$，用反射先放大至 $\sum_{S_a>0}U_a^2/S_a$。在 $S_a\ge S/(2\ell)$ 的行上直接估计。在 $0<S_a<S/(2\ell)$ 的行上，用 $|U_a|\le L S_a$ 和 $S_a\le (2\ell/S)(S_a-S/\ell)^2$。合并得
$$
 Y_\ell\le\frac{2\ell}S\left(\sum_a U_a^2+L^2\sum_a(S_a-S/\ell)^2\right).
$$
对 $u,I$ 用采样界并用 $\|u\|_2^2\le L^2 S$ 和 $\|I\|_2^2=S$，得 $\mathbb E_\ell Y_\ell\ll Q L^3$。因而
$$
 \frac1{N\mathfrak S}\mathbb E_\ell\sum_a |B_a-T/\ell|
 \ll L^{-\varepsilon/2}.\tag{17}
$$
这一步不需要新范围内每行都非空。若 $\varepsilon$ 很小，收敛可能很慢。

## 3. 还原逐偶数问题

取 $H=\lfloor\sqrt Q/4\rfloor$，保留不含高度至多 $H$ 关系的行。由于 $2H^2<\ell$，按[精确计数](slopes.md)和普通素数定理，平均保留比例 $\rho_N$ 仍趋于 $\rho=1-3\log 2/(4\pi^2)$。将 (16) 用于筛后行中心化的 $h$，由 (17) 得
$$
 \frac{\mathbb E_{\ell\in\mathcal P_Q}
  \sum_{a\in A_\ell(H)}\sum_j\lambda_j
  Z_a(s_j) Z_b(s_j)e(-s_jc_a/\ell)}{N\mathfrak S}
 =\rho_N\left(\frac{G(N)}{N\mathfrak S}-1\right)+O_\varepsilon(L^{-\varepsilon/2}).
$$
此时 $m\le 2L^A+1$，$\ell>8m^2$ 对充分大的 $N$ 成立。以 $-.94$ 为下界仍属未证的充分条件。模数和行数增加，单模的行数乘频率数仍与 $N$ 同阶。上述方法压缩了每行所需的频率集合，尚未产生真素数独有的正下界。

[有限域回归](nodes.py)在 9 组参数上直接解矩方程并逐行与整数反射比较，见[原始记录](nodes.json)。17083 行全部相符。把取整后的频率改用等权时，有 17046 行在相应有限域中出错。有限域回归只验证代数重构，正实权界依靠第 1 节的范数证明。
