# 删去表示需要多少合数质量

固定偶数 $N\ge4$，$L=\log N$，$f(n)=1_{n\ {\rm prime}}\log n$。全页向量均支于 $1\le n<N$，反射为 $Jn=N-n$，$G(f)=\sum f(n)f(Jn)$。本页是有限不等式，不用素数分布估计。它检验[三因子模型](triples.md)覆写真实表示的代价。

## 1. 有限稳定性界

设 $0\le b(n)\le\log n$，定义
$$
 M=\sum_n(f(n)-b(n)),\qquad C=\sum_{n\ {\rm composite}} b(n).
$$
$M$ 可以为负。因 $b(1)=0$，在素数位置删除的质量为 $M+C$。任意固定目标有
$$
 \boxed{G(f)-G(b)\le 2\!\!\sum_{\substack{p<N\ {\rm prime}\\ N-p\ {\rm prime}}}
 (\log p-b(p))\log(N-p)\le 2L(M+C).}\tag{14}
$$
先丢掉 $G(b)$ 中含合数的非负项。在素数对上用 $xy-uv=(x-u)y+x(y-v)-(x-u)(y-v)$，其中 $x\ge u\ge0,y\ge v\ge0$，最后一项可删。前两项按反射合并。这也覆盖素数中点。若 $G(b)=0$ 且 $M=o(N\mathfrak S/L)$，则 $C\ge G(f)/(2L)-o(N\mathfrak S/L)$。

更精确地，若 $G(b)=0$，对每个无序非中点素数对至少要删去权重较小的一端，素数中点必须全删。仅考虑素数位置时，最低代价恰为
$$
 \sum_{p<N/2,\ p,N-p\ {\rm prime}}\log p+1_{N/2\ {\rm prime}}\log(N/2).
$$
每对只删小端就能达到。该极值没有同时强加总质量或剩余类约束。

实际上第一步的界有一致的相对精度。令 $m=1_{N/2\ {\rm prime}}\log(N/2)$，$K$ 表示上述最小代价。对每个非中点配对，较大素数的对数介于 $L-\log 2$ 与 $L$ 之间，故
$$
 m+\frac{G(f)-m^2}{2L}\le K\le
 m+\frac{G(f)-m^2}{2(L-\log 2)} .\tag{16}
$$
当 $G(f)=m^2$ 时两端完全相同。这个估计没有用素数定理。若 $G(f)\gg N\mathfrak S$，则 $K=(1+O(1/L))G(f)/(2L)$，一个总质量近乎不变的删对模型必须至少补回这个量级的合数质量。

## 2. 排除保持奇偶符号的替代模型

若支集还满足 $\mu(n)=-1$，每个支集内的合数至少有三个素因子。故取
$$
 U=\sum_n b(n)\sum_{p\mid n,\ p\le n^{1/3}}1
$$
就有 $C\le U$，而对真素数 $U=0$。若更有最小素因子 $>n^{1/12}$，置
$$
 V=\sum_n b(n)\sum_{p\mid n,\ p\le n^{1/3}}\log p .
$$
对 $n>\sqrt N$ 的合数，内和至少为 $L/24$。小数部分用 $\sum_{n\le\sqrt N}b(n)\le\sqrt N L$。于是
$$
 G(f)-G(b)\le 2L M+\min\{2LU,48V+2\sqrt N L^2\}.\tag{15}
$$
这给出一项可检验的要求。若真权的加权表示量有 $\gg N\mathfrak S$，替代权总质量达到上述精度却把目标完全抹去，必有 $U\gg N\mathfrak S/L$ 和 $V\gg N\mathfrak S$。反过来，仅匹配单点的 Liouville 和 Möbius 符号并不能迫使这两个量小。

## 3. 为什么这个检验仍然不够

若 $b$ 与真素数同时满足[半素数模型第 5 节](stress.md)的小模数及二阶矩要求，结合[最简分数公式](primitive.md)，取 $c=8/\pi^2$ 就有
$$
 2\mathbb E_Q(E_q^{-*}(b)-E_q^{-*}(f))
 \le 2cL(M+C)+O_B(NL^{-B}).
$$
要给真权的反对称能量上界，需要反过来比较，或直接估计该能量。若试图从一个拥有大量配对的替代权推出真权的正下界，则另一个方向的粗界 $G(b)-G(f)\le 2LC$ 可由删去含合数项得到。但 $C=o(N\mathfrak S/L)$ 时，要证明这种替代权有大量配对本身仍然困难。以上均没有推出真权 $G(f)>0$。
