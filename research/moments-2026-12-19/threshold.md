# When do three moments still certify a prime pair?

**Research note, 19 December 2026.** The finite identities and the rational enclosures below are reproducible. Sections 3–5 propose an analytic argument for independent review. No priority is claimed. This note does not exclude an exceptional even target.

## 1. What is observed

For an integer $k\ge4$ use the disjoint supports

* $F$, odd primes,
* $U_k$, odd $n=pqr$ with $p<q<r$ primes, $p^k>n$ and $q^3>n$,
* $V_k$, the same triples with $q^3<n$.

Each letter also denotes the sequence with weight $\log n$ on its support and zero elsewhere. There is no equality case for $q^3=n$. Mark $n$ by the number of prime divisors $\le n^{1/3}$, capped at two. On these supports the marks are respectively 0, 1 and 2. Count **ordered** pairs, including a possible midpoint once. For positive-integer additive convolution at $N$, write

$$
(A,B,C,D,E,H)=(F*F,2F*U_k,2F*V_k,U_k*U_k,2U_k*V_k,V_k*V_k)(N).
$$

These are the six unordered mark classes $00,01,02,11,12,22$, with both orientations already included. If $b=F+U_k+V_k$, let brackets sum a function of the two marks $x,y$ against $b(n)b(N-n)$. The data retained are

$$
(g,m,t,v,r_0)=
\left(\langle 1\rangle,\langle x+y\rangle,
\left\langle {x\choose2}+{y\choose2}\right\rangle,
\langle xy\rangle,\langle xy(x+y-2)/2\rangle\right).
$$

These determine all mixed moments of total degree at most three by symmetry and $x^3=3x^2-2x$. Expanding the six classes gives

$$
4(g-m+t)+3v-2r_0=4A-D .
$$

The largest lower bound for $A$ over all **nonnegative real tables** consistent with these data is

$$
L_3=\max(0,A-H,A-C/2,A-D/4).
$$

Indeed the null direction of the five moments is $(1,-4,2,4,-4,1)$, so the maximum downward change in $A$ is $\min(A,H,C/2,D/4)$. Equivalently, with $Z=g-m+t+v-r_0$, the three nonzero candidates are $Z,Z+(r_0-t)/2,Z+(2r_0-v)/4$. The actual table need not attain its relaxation's minimum. A zero value for $L_3$ says nothing against Goldbach.

## 2. Two constants and an exact numerical test

For real $k>3$ put

$$
a_k=\int_{1/k}^{1/3}\frac{\log(2-3u)}{u(1-u)}\,du,\qquad
a_k+b_k=\int_{1/k}^{1/3}\frac{\log((1-2u)/u)}{u(1-u)}\,du.
$$

Both masses increase strictly with $k$. Write $z=k-1$. The substitution $t=(1-u)/u$ replaces the first integrand, with reversed limits, by $\log((2t-1)/(t+1))\,dt/t$, and the second by $\log(t-1)\,dt/t$. For $\Delta_j=(2^{-j}-z^{-j})/j^2$ this gives

$$
a_k=\log2\log(z/2)-\sum_{j\ge1}\big(2^{-j}+(-1)^{j+1}\big)\Delta_j,\quad
a_k+b_k=\frac{\log^2z-(\log 2)^2}{2}-\sum_{j\ge1}\Delta_j .
$$

The tails after $J$ terms have absolute bounds $2^{1-J}/(J+1)^2$ and $2^{-J}/(J+1)^2$. For logs, reduce the argument by powers of two to $1\le y\le2$ and sum the odd-power series in $(y-1)/(y+1)$ with a geometric remainder. [Exact rational arithmetic](constants.py) gives [integer enclosures](constants.json) with scale $10^{18}$. In particular

$$
b_8<1<b_9,\qquad a_{99}<2<a_{100},\qquad
99.4601802243<k_*<99.4601802244\quad(a_{k_*}=2).
$$

The last assertion uses monotonicity and endpoint evaluations. It is a numerical fact about these integrals. The first integral diverges like $(\log 2)\log k$ as $k\to\infty$.

## 3. Proposed consequence for almost all targets

Fix $k$ and $A_0>0$. For $X/2<N\le X$ define $\mathfrak S(N)=\sum_{d\ge1}\mu(d)^2c_d(N)/\varphi(d)^2$, where $c_d$ is the Ramanujan sum. We propose that apart from $O_{k,A_0}(X(\log X)^{-A_0})$ even targets the six masses, divided by $N\mathfrak S(N)$, equal

$$
(1,2a_k,2b_k,a_k^2,2a_k b_k,b_k^2)+O_{k,A_0}((\log X)^{-A_0}).
\tag{1}
$$

A proof using the classical Siegel–Walfisz theorem and Vaughan's prime exponential sum estimate is detailed below. No zero hypothesis is used. The positive lower bound for the even singular series follows from its Euler product. The three nontrivial lower bounds in Section 1 therefore have limiting ratios $1-b_k^2,1-b_k,1-a_k^2/4$.

* For $4\le k\le99$ the last ratio is positive. At 99 it exceeds $0.00317$. At 12 it exceeds $0.90985$.
* For $k\ge100$ all three ratios are strictly negative. The real-table lower bound is then **exactly zero** outside the exceptional set although $A>0$ there.
* The conclusion about vanishing is simultaneous for all $k\ge100$, including removal of the lower cutoff on $p$. Apply (1) just at 100 and use that $C,D,H$ can only increase while $A$ is unchanged. The positive conclusion holds simultaneously below 100 by the reverse comparison at 99. No uniform error term in growing $k$ is required.
* In the uncut model $D/A$ exceeds any prescribed constant outside an exceptional set of the above order, with a constant depending on the prescribed value. First fix $k$ sufficiently large and then let $X$ grow. This order of limits matters.

The simpler cubic score $[7(g-m)+6(t+v)-4r_0]/8$ has limiting ratio $1-((1+b_k)^2+a_k^2)/8$, already negative for $k\ge14$. Optimizing over the six classes thus changes which ranges this particular test can use. The computations at small $N$ cannot predict the limiting sign.

## 4. Prime and triple transforms

Put $L=\log X$ and $e(t)=\exp(2\pi i t)$. For any of the three sequences $W$, write $c(W)=1,a_k,b_k$ respectively and $T_W(\alpha)=\sum_{n\le X}W(n)e(n\alpha)$. Fix $B>0$ and $Q=L^B$.

**Small moduli.** For $d\le Q$, $(h,d)=1$ and $0\le y\le X$, the proposed input here is

$$
\sum_{\substack{n\le y\\n\equiv h\bmod d}}W(n)
=\frac{c(W)y}{\varphi(d)}+O_{k,B,J}(XL^{-J})\qquad(J>0).
\tag{2}
$$

For $F$ this follows from Siegel–Walfisz, deleting prime powers and 2. For triples discard $n\le\sqrt X$ at cost $O(\sqrt X L)$. The three factors are now $>X^{1/(2k)}>Q$. Freeze $p,q$ first. The variable $r$ runs in one interval in one unit class. Replace its prime sum by $dr/(\varphi(d)\log r)$. The progression condition is now exhausted. Next replace $q,p$ by $dq/\log q,dp/\log p$ without a progression. At each step the conditions are linear in the logarithms, so a slice in the current variable is an interval. If the other variables have product $v$, each endpoint is at most $X/v$ and at least $X^{1/(2k)}$ for a nonempty slice. Partial summation with $\log(pqr)$ costs $O(L)$, summing or integrating the other reciprocal factors costs $O(L^2)$. Choose the input saving larger than $J+4$. Strict endpoints contribute at most the same error, since $X/v\ge X^{1/(2k)}$. No composite in the retained support is non-coprime to $d$.

With $s=pqr$, $u=\log p/\log s$, $v'=\log q/\log s$, the differential after these replacements is

$$
\frac{ds\,du\,dv'}{u v'(1-u-v')}.
$$

The absolute Jacobian before the log factors is $(\log s)^2$. Integrate $v'$ from $u$ to $(1-u)/2$ for the total and from $1/3$ to $(1-u)/2$ for $U_k$. This yields precisely the integrals of Section 2. The discarded part of the main term costs $O_k(\sqrt X)$.

**Away from small denominators.** Take major arcs $|\alpha-h/d|\le 2Q/X$ about reduced fractions with $d\le Q$, on the circle. Outside them Dirichlet approximation gives $(h,d)=1$, $Q<d\le X/Q$, $|\alpha-h/d|\le d^{-2}$, using $\lfloor X/Q\rfloor$ as the denominator limit. Vaughan's estimate for the von Mangoldt sum gives

$$
|T_F(\alpha)|\ll (X/\sqrt d+\sqrt{Xd}+X^{4/5})L^4+\sqrt X L^2 .
$$

Here and in (2) we use the classical estimates as stated, for instance, in H. Davenport, *Multiplicative Number Theory*, 3rd ed., revised by H. L. Montgomery, Springer, 2000 (Siegel–Walfisz and the method of Vinogradov).

For either triple sum again discard products $\le\sqrt X$. Group $p$ against $m=qr$. The factorization $q<r$ into two primes is unique. For each $m$, the permitted values of $p$ lie in an interval $I_m$, since all remaining inequalities are linear in $\log p$. On dyadic boxes $p\sim P,m\sim M$, split $\log(pm)$ additively. Each resulting sum has coefficients of size at most $L$ in both variables. Cauchy–Schwarz in $p$ absorbs its prime indicator. After expansion the inner sum runs over **integers** in $I_m\cap I_{m'}$ and a dyadic interval, so the squared sum is

$$
\ll L^4 PM\left(P+\sum_{1\le j\le 2M}\min(P,\|j\alpha\|^{-1})\right).
$$

Group consecutive $j$ in blocks of length $\lfloor d/2\rfloor$. Distinct points in one block are separated modulo one by at least $1/(2d)$, by comparing to $h/d$. Each block costs $O(P+d\log(2d))$. Thus the square is

$$
\ll L^5 PM(P+M+PM/d+d).
$$

A nonempty box has $PM\le X$ and both sides $\gg X^{1/(2k)}$. Summing $O(L^2)$ boxes gives a bound $\ll_k XL^5(Q^{-1/2}+X^{-1/(4k)})$ for either triple transform, including the discarded part. This needs $k$ fixed.

## 5. Recovering the singular series and exceptional set

Given any desired log saving $T$, take $B$ large compared with $T$ and $A_0$, then take $J$ in (2) sufficiently large compared with $B,T$. Outside the major arcs every transform has supremum $\ll XL^{-T}$. For any two of the three sequences, Bessel's inequality bounds the sum of squared minor-arc coefficients by $O(X^3 L^{2-2T})$, since $\sum_{n\le X}|W(n)|^2\le XL^2$. Thus at threshold $XL^{-A_0}$ the exception count is $O(XL^{2+2A_0-2T})$.

On each major arc, partial summation of (2) over the reduced residue classes gives

$$
T_W(h/d+\beta)=c(W)\frac{\mu(d)}{\varphi(d)}I(\beta)+O(XL^{-J+2B}),\qquad
 I(\beta)=\int_0^X e(t\beta)\,dt .
$$

Terms on non-unit classes contribute at most $O_k(\sqrt X L+Q L)$ and are absorbed. The arcs are disjoint for large $X$ and have total measure $O(Q^3/X)$. Their integrated product errors are $O(XL^{-A_0})$ by increasing $J$. The common truncated integral of $I(\beta)^2 e(-N\beta)$ differs from $N$ by $O(X/Q)$ by Fourier inversion for the triangular convolution and $|I(\beta)|\ll\min(X,1/|\beta|)$. Its multiplier is $\sum_{d\le Q}\mu^2(d)c_d(N)/\varphi(d)^2$, of absolute size $\ll(\log(2Q))^2$ by the Euler product and Mertens' bound.

For the tail use $|c_d(N)|\le(d,N)$ and $\sum_{N\le X}(d,N)\le X\tau(d)$ by expanding the gcd. Consequently

$$
\sum_{N\le X}\sum_{d>Q}\frac{\mu^2(d)|c_d(N)|}{\varphi(d)^2}
\le X\sum_{d>Q}\frac{\tau(d)}{\varphi(d)^2}\ll XQ^{-1/2}.
$$

The last bound follows from $\tau(d)(d/\varphi(d))^2\ll d^{1/2}$. Markov at $L^{-A_0}$ and the finite union over the six pairs prove the proposed (1) with the stipulated exceptional size. This final averaging is precisely where the argument leaves room for individual failures. The method does not furnish the missing positive pointwise estimate.
