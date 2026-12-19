# Does grouping by an arithmetic progression help?

**Candidate extension of [the threshold argument](threshold.md), 19 December 2026.** The analytic estimates below await independent review. This argument uses only polylogarithmic moduli. In particular it does not require the proposed distribution levels of paper 05.

## An ordered table for a single cell

Use the three weights $F,U_k,V_k$ defined in the [previous note](threshold.md). Keep $n$ in a half-open interval $I\subset[0,N]$ and in one class $n\equiv b\bmod d$. The other summand is $N-n$. Denote the nine masses by $W_{ij}$, where $i,j=0,1,2$ are the ordered marks. They need not be symmetric within this cell. Suppose we know every moment $\sum_{ij} i^s j^t W_{ij}$ of total degree $s+t\le3$, with the convention $0^0=1$.

Let $z=(1,-2,1)$. The only undetected direction is the matrix $zz^\top$. Indeed the functions $x^s y^t$ with $0\le s,t\le2$ form a basis on the nine points by univariate interpolation twice. The only missing monomial in that basis is $x^2y^2$, since $x^3=3x^2-2x$ on the grid. Both the constant and the linear moment of $z$ vanish. Therefore all nonnegative tables with these observations lie on the line $W+\lambda zz^\top$. The smallest attainable upper-left entry is

$$
\max\left(0,\ W_{00}-W_{02},\ W_{00}-W_{20},\
W_{00}-W_{22},\ W_{00}-W_{11}/4\right).
\tag{2}
$$

The formula follows by decreasing $\lambda$ from zero until a positive entry of $zz^\top$ exhausts a mass. The four differences are determined by the data. When (2) vanishes, $W'=W-W_{00}zz^\top$ is an explicit nonnegative table without a prime pair. The argument preserves the two one-sided marginals. Measuring $x^2y^2$ would change the conclusion, since its pairing with $zz^\top$ is 4.

## Proposed uniform statement

Write $L=\log X$, and fix $C,H,A>0$. Except for $O_{C,H,A}(XL^{-A})$ even $N\in(X/2,X]$, the following comparison is proposed simultaneously for all $d\le L^C$, all $b$ with $(b(N-b),d)=1$ and all intervals of length at least $XL^{-H}$ in $[0,N]$.

* For every integer $4\le k\le99$, the last difference in (2) is positive.
* For every integer $k\ge100$, and with the smallest-factor cutoff removed, (2) vanishes. The true $W_{00}$ is positive.

This comparison concerns the **individual cell** and the relaxation to nonnegative real tables. It extends to a disjoint partition into such cells when the observables are the stated moments on the atoms. In that case the modified tables can simply be added for unions of atoms. For reflection-paired cells the modification commutes with transpose.

It does **not** give a nonnegative model for every simultaneous refinement. Knowing two overlapping intervals with nearby endpoints allows subtraction to isolate a short interval. For instance, the difference of the zeroth moments on $(0,t+1]$ and $(0,t]$ isolates one position. Its mark distribution can be determined from the mass and first moments if the mass is positive and the data are known to arise from a single position. A tablewise obstruction alone gives no consistent substitute at that resolution. Nonadmissible classes and extra arithmetic constraints are outside the comparison.

## Proof of the proposed estimate

Take $k=99,100$ only. Denote the single-weight constants by $\lambda_0=1,\lambda_1=a_k,\lambda_2=b_k$. We claim the following simultaneous estimate for arbitrary fixed $J>0$, after deleting $O_{A,C,H,J}(XL^{-A})$ targets, with $\psi_N(d)$ counting the admissible classes:

$$
W_{ij}=\lambda_i\lambda_j\,|I|\,\mathfrak S(N)/\psi_N(d)+O(XL^{-J}).
\tag{3}
$$

Here real length replaces the integer count at a cost absorbed in the error. In this proof first work with fixed intervals in $[0,X]$ and replace $|I|$ by $|I\cap[0,N]|$. This makes each Fourier transform independent of the target.

**Minor arcs and endpoints.** Use the arcs of Sections 4–5 of the [threshold argument](threshold.md), of radius $2Q/X$ with $Q=L^B$. Restrict only the first transform by the interval and congruence. Its squared integral is at most $XL^2$. The second is unrestricted, so for arbitrarily large $T$ it is $O(XL^{-T})$ off the arcs by choosing $B$ sufficiently large. Bessel at threshold $XL^{-J}$ costs $O(XL^{2+2J-2T})$ exceptions for each fixed test. It suffices to take endpoints on a mesh of width at most $XL^{-J-5}$. There are $O(L^{2J+10})$ interval choices and $O(L^{2C})$ residue tests. Take $2T>A+4J+2C+14$. Moving to the mesh changes either sum by at most $O((1+XL^{-J-5})L^2)$, using the pointwise log bound, $\psi_N(d)\ge1$ and $\mathfrak S(N)\ll L^2$.

**Major arcs.** Put $l=[d,q]$. At $a/q+\beta$ the coefficient of $\lambda_i \int_I e(x\beta)\,dx$ for the restricted transform is

$$
\frac{1}{\varphi(l)}\sum_{\substack{u\bmod l\\(u,l)=1\\u\equiv b\bmod d}}e(au/q).
$$

This follows from (2) in the previous note, with the small-modulus exponent increased to $B+C$. Subtract the two endpoints, apply partial summation, and absorb $O_k(\sqrt X L+lL)$ for non-units. Summing over at most $L^{B+C}$ classes and paying $O(Q)$ for the phase still leaves arbitrary log savings because the input precision is chosen last. The second transform contributes $\lambda_j\mu(q)/\varphi(q)$ times its integral over $[0,X]$. Multiplying and summing over primitive numerators gives the local coefficient

$$
K_q=\frac{\mu(q)}{\varphi(q)\varphi(l)}
 \sum_{\substack{u\bmod l\\(u,l)=1\\u\equiv b\bmod d}} c_q(u-N).
$$

For squarefree $q=sv$, $s\mid\operatorname{rad}(d)$ and $(v,d)=1$, the Chinese remainder theorem gives

$$
K_{sv}=\frac1{\varphi(d)\varphi(s)}
 \frac{\mu(v)^2 c_v(N)}{\varphi(v)^2}.
\tag{4}
$$

For primes dividing $s$ the Ramanujan sum is $-1$ by admissibility. For primes dividing $v$ its average over units is $-c_p(N)/(p-1)$. These two cases account for every local sign, including the prime 2. Multiplication of the local factors gives $\sum_{q\ge1}K_q=\mathfrak S(N)/\psi_N(d)$. In detail, at $p^j\Vert d$, $\psi_N(p^j)=p^{j-1}(p-1)$ for $p\mid N$ and $p^{j-1}(p-2)$ otherwise. In either case the quotient's local factor is $p/((p-1)\varphi(p^j))$.

The integral of the product on the full frequency line is $|I\cap[0,N]|$ by convolution. Truncation costs $O(X/Q)$ per unit of absolute coefficient mass, since both transforms decay as $O(1/|\beta|)$. Here $\sum_{q\le Q}|K_q|\ll L^{C+2}$ follows at once from (4), the trivial $s$ count and $\sum_{v\le Q}1/\varphi(v)\ll(\log(2Q))^2$. For the omitted tail use $s\le L^C$ and the previous note's absolute tail estimate to get, for each $d$,

$$
\sum_{N\le X}\mathbf1_{(b(N-b),d)=1}\sum_{q>Q}|K_q|
 \ll XL^C (Q/L^C)^{-1/2}.
$$

Markov at $L^{-J}$ and the union over $d,b$ cost $O(XL^{J+7C/2-B/2})$ exceptions. This tail does not vary with $I$. Increase $B$ to cover the minor arcs, the integral tail and this last bound, then choose the small-modulus precision. This proves (3) under the inputs described above.

**Decision.** Take $J>C+H+2$. On the long cells the common scale is $\gg XL^{-H-C}$ for even $N$. At 99, $a_{99}<1.997$ and at 100, $a_{100}>2.003$ and $b_{100}>2$ by the [rational enclosures](constants.json). The constants for $W_{02},W_{20},W_{22},W_{11}$ are $b_k,b_k,b_k^2,a_k^2$. Thus (2) is strictly positive at 99 and zero at 100 when the normalized errors are below $10^{-3}$. The other $k$ follow by monotone inclusion of each triple class, with $W_{00}$ fixed. The exceptional targets have not been removed from the underlying Goldbach problem.
