# Realizing a zero table with bounded weights on the actual integers

**Proposed application of the [ordered-cell argument](cells.md).** The criterion in Section 1 is finite. The asymptotic conclusions require the proposed estimate (3) there. These weights are allowed to depend on the target. They do not preserve arbitrary prime statistics.

## 1. Exact capacity criterion

Fix an even $N$ and a set of integers $S\subset[1,N-1]$ invariant under $n\mapsto N-n$. Partition $S$ into disjoint cells carried to cells by reflection. On each cell $R$, let $C_{ij}$ denote the mass at marks $i,j$ when all available endpoints carry weight $\log n$, with zero elsewhere. Use the supports $F,U_k,V_k$ from [the three-moment model](threshold.md). Endpoints outside their union are unavailable. Set

$$
B_t=F+tU_k+tV_k,\qquad 0\le t\le1,\qquad c=(1,t,t).
$$

Keep these weights only on $S$. Its pair table is $W_{ij}=c_i c_j C_{ij}$. Thus all allowed primes have full weight. Write $A=C_{00}$ and $z=(1,-2,1)$. We seek a weight $0\le b(n)\le\log n$ on the same allowed positions, giving identical paired moments of degrees at most three in every cell, with no positive prime-prime pair.

This is possible **if and only if**, in each cell,

$$
0\le T_{ij}=W_{ij}-A z_i z_j\le C_{ij}\quad(0\le i,j\le2).
\tag{5}
$$

Necessity follows from the one-dimensional kernel computed in the [ordered-cell argument](cells.md) and the desired $T_{00}=0$. For sufficiency, if $n$ belongs to a pair of type $ij$ in cell $R$ with $C_{ij}>0$, set

$$
 b(n)=\log n\,\sqrt{T_{ij}/C_{ij}} .
$$

Use zero for other positions. The reflected cell has transposed entries and the same $A$, so the two square roots coincide. Each product is multiplied by the required ratio. This works at the midpoint as well. The resulting weight is a single function for this partition and target. Every positive position has Möbius and Liouville signs $-1$. This statement is about the moments of the products $b(n)b(N-n)$, not separate one-variable statistics of $b$.

Whenever $A>0$, (5) requires

$$
 t^2 C_{11}\ge4A,\qquad
 (1-t)\min(C_{01},C_{10})\ge 2A.
\tag{6}
$$

These two requirements compete. In particular the relaxation that only asks $T\ge0$ can give a misleading answer if the upper capacities are omitted.

## 2. A second threshold

Use the long progression cells of [estimate (3)](cells.md). Write $a=a_k,b=b_k$ for the two integral constants. In an admissible cell the limiting full-capacity matrix after dividing by $|I|\mathfrak S(N)/\psi_N(d)$ is the outer product of $(1,a,b)$ with itself. Consequently (6) requires $ta\ge2$ and $(1-t)a\ge2$ in the limit. Their sum forces $a\ge4$. More directly, without taking any limit in $t$, it requires

$$
 2\sqrt{A/C_{11}}+2A/C_{01}\le1 .
$$

Zero denominators make (6) impossible for $A>0$.

The [rational enclosures](constants.json) give
$$
 3.99982718<a_{1801}<3.99982719,\qquad
 4.00021169<a_{1802}<4.00021170,\qquad b_{1802}>23.
$$

* For every integer $4\le k\le1801$, the last necessary condition fails in an admissible cell outside the exceptional set for 1801. The left hand side tends to $4/a_{1801}>1$ there and can only increase when $k$ decreases. Even target-dependent choices of the common scalar $t$ cannot fix this.
* For every integer $k\ge1802$, take $t=1/2$. At 1802 the limiting entries that must cover decreases are $b/2,b/2,b^2/4,a^2/4$, exceeding $1,1,1,4$. The available headroom for the four increases is $a/2,a/2,3ab/4,3ab/4$, all exceeding 2. All comparisons are strict and the normalized errors tend to zero. Larger $k$ increase the capacities and keep $A$ fixed, so the argument also covers the uncut model.

This is a sharp integer boundary for this prescribed family of reference weights and information. The smaller boundary 99/100 concerns only the nonnegative table relaxation for a different baseline. In particular, taking $t=1$ leaves no spare capacity at 01. The conclusion has no implication that a genuine prime weight might have no prime pairs.

## 3. Simultaneous tests on one partition

For example take integers $N/4<n<3N/4$, and split the interval into one or more reflection-compatible blocks of length at least $X(\log X)^{-H}$. In each block use residues modulo one common $d_0\le(\log X)^C$. Use half-open endpoints representing exactly those integer sets. Even if the modulus and the partition are selected after seeing $N$, (3) applies to the admissible cells simultaneously. A nonadmissible cell contains no prime pair for sufficiently large $X$, since both summands would be primes larger than $d_0$. It can be left unchanged.

For $k\ge1802$ this gives one replacement weight that works for every union of cells. In particular it works for all coarser residues modulo divisors of $d_0$. One can include all moduli up to $c\log\log X$ for fixed $c>0$ by taking their least common multiple, whose logarithm is $O_c(\log\log X)$ by Chebyshev's bound. The constant $C$ is chosen accordingly. No consistency across all targets, overlapping new partitions, or absolute prime counts is asserted. The comparison fails to address the remaining pointwise lower bound for actual prime weights.

## 4. A check on actual integer positions at 30030

The following example needs no distribution estimate. Restrict the support to the [41 specified unordered pairs](witness.json) at $N=30030$ and use one cell. The small ends are listed by type. The only prime pair **in the selected support** is $7529+22501$. The counts for types $00,01,02,11,12,22$ are respectively $1,8,4,16,8,4$. The [exact test](witness.py) factors every endpoint.

First give each position capacity one. With primes at one and triples at one half, the ordered table and its substitute are

$$
W=\begin{pmatrix}2&4&2\\4&8&2\\2&2&2\end{pmatrix},\qquad
T=\begin{pmatrix}0&8&0\\8&0&6\\0&6&0\end{pmatrix}.
$$

The second table is realized with unit weights on 01 pairs and weights $3/4,1$ on the small and large ends of each 12 pair. Set every other weight to zero. The ten mixed moments through degree three agree. The $x^2y^2$ moments are 56 and 48.

The same positions also admit a substitute under the logarithmic caps with baseline $B_{1/2}$. To see this without rounding logs, $h(n)=\log n\log(N-n)$ increases for $1<n<N/2$, since the sign of $h'(n)$ is that of $(N-n)\log(N-n)-n\log n$. The sole selected prime pair has the smallest lower endpoint. Thus every other pair contributes at least its full-capacity mass per orientation. With $A=2h(7529)$, this gives $C_{01},C_{10}\ge4A$, $C_{02},C_{20}\ge2A$, $C_{11}\ge16A$, $C_{12},C_{21}\ge4A$ and $C_{22}\ge4A$. These inequalities imply (5) for $t=1/2$. Use the square-root construction of Section 1 for this version. The rational substitute was only for the unit caps.
