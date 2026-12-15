# A rank inequality uniform in the entrance and the final wall run

**PROVED using a finite-exact prime panel.** For a hypothetical even first failure $W_n=X-1\ge2$ at any $n\ge268,992,510$, let $s$ be the last preceding one and $u=n-s$. On the actual winner through $A(s,u)=X$, let $k$ be its last payment up to $s$. Suppose that the incoming height at $k-1$ is even and that the path paid nothing on dates $r+1,\ldots,k-1$ for some $0\le r<k$, $r<16,384$. This includes the four payments at $1,2,k,s+1$ with a four paying one into three.

No restriction on $u$ or $k$ is needed. On dates $k\le t<s$ form the four binary tables indexed by the quotient and remainder of $t+1$ modulo $B=16,384$. Use one row for each quotient, fill unobserved sites with zero, and test either column $u$ (driver) or $u-1$ (marker).

| Observable at the site | Necessary binary rank |
|---|---:|
| Odd driver | 16,381 |
| Even driver | 16,380 |
| Odd marker | 16,381 |
| Even marker | 16,380 |

In particular $s-k\ge(16,381-2)B+2$ since the interval of dates has to meet at least 16,381 different quotient blocks. Every rank-$l$ prediction of the odd driver misses at least $16,381-l$ sites in **different blocks and different residues** when this is positive. The difference matrix has that much rank and a nonsingular minor has a nonzero permutation term. These are uniform lower bounds on prediction errors for this specified class. The actual driver remains free to have large rank.

## Continue the prime polynomial backwards

Use the notation and [unshifted terminal Newton construction](GILBREATH-ODD-SUPPORT.md) with the [two driver columns](GILBREATH-TWIN-PATH.md). The labels are $f_i=(p_i-1)/2\bmod2$ for consecutive odd primes beginning at 3. Put $\Delta=1+S$ with forward shift $S$. For integer $x$ let $P_D(x)=\binom xD\bmod2$, periodically extended to negative indices with any dyadic period above $D$. The wall gives $\Delta^{t+1} f_0=W_t\bmod2$. Since $W_{s+1},\ldots,W_n$ are even, the whole prime prefix through $n+1$ agrees with the extension
$$
 F(i)=f_0+\sum_{t=0}^s (W_t\bmod2)P_{t+1}(i).
$$
This is the step that removes the restriction on $u$. Expand the same polynomial at either $b=u$ or $u-1$, **including its values to the left of $b$**. Its coefficients $c_D=\Delta^D F(b)$ are the physical driver or marker parities at $D=t+1$ for $0\le t\le s$, and $c_{s+1}=1$. The identity follows from Pascal or binomial translation, valid on the entire integer line. For even indicators use
$$
 F^*(i)=F(i)+H(i),\qquad H(i)=P_{s+1}(i-b-1)=\sum_{D=0}^{s+1} P_D(i-b)
$$
over the binary field. Indeed in the translation by $-1$ every coefficient of $(1+z)^{-1}$ is one. This complements the coefficients including the top one. Simply changing a bit at $b$ would not justify continuing the modified polynomial backwards.

## The rank that can cross the incoming interval

First use $F$, or use $F^*$ throughout for the even case. Take complete width-$B$ rows aligned at $b$, so $i=b+yB+z$, $0\le z<B$. Let $E$ be the matrix of Newton coefficients in orders $k<D\le s+1$, with zeros elsewhere. The large-order part is
$$
              \sum_{d,\omega}P_d(y) E_{d,\omega}P_\omega(z).
$$
Lucas factorization holds also at negative $y$ by periodicity. Its rows lie in a common space $V$ of dimension at most $\operatorname{rank} E$. The remaining rows are vector-valued Newton polynomials in $y$ of degree at most $\ell=\lfloor k/B\rfloor$. Work modulo $V$ and difference successive rows. The resulting polynomial has degree at most $\ell-1$ and vanishes identically when $\ell=0$.

The incoming winner of row $k-1$ covers labels $[a,a+k]\subseteq[u,n+1]$. Let $\rho$ be the differenced rank of the complete rows in $[a+1,a+k-1]$, with zero for fewer than two rows. On this interval $H$ vanishes for either origin $b$, because $0\le i-b-1\le s$. There are at least $\ell-1$ complete rows whatever the alignment. Thus at least $\max(0,\ell-2)$ consecutive samples of the degree-$(\ell-1)$ difference polynomial lie in a space of dimension at most $\rho$ modulo $V$. Any $\ell$ consecutive samples determine the polynomial by triangular Newton inversion after translation. At most two additional samples suffice. Therefore on **any** aligned panel inside $[0,n]$ the differenced rank $R$ of the original signs satisfies
$$
                  R\ \le\ \operatorname{rank} E+\rho+2
                               +2[\,\text{even test}\,].              \tag{1}
$$
For the last term, $H$ costs at most two ranks by the two possibilities for the borrow in $z-1$. The rank inequality itself needs no incoming height or payment assumption. For odd indicators omitting the top coefficient from $E$ costs at most one more. For even indicators that coefficient is already zero.

For the stated winner, the row-$r$ support of its even incoming height is all even by the [route gcd identity](GILBREATH-ROUTE-GCD.md). Therefore $\Delta^{r+1} f$ vanishes wherever supported in $[a,a+k]$. Since $r<B$, the labels there are $B$-periodic by $\Delta^B=1+S^B$ and $\rho=0$. More generally, if the incoming signs have $e$ errors against any $B$-periodic word then $\rho\le e$, since one changed entry contributes rank at most one even after row differencing. Thus (1) also measures the tradeoff when the incoming route is allowed to pay.

## Every alignment at once

**FINITE-EXACT.** Use the [newest-pivot sliding method](../../../research/gilbreath-collar-4096-newest-pivot-sliding-alignment.md) on the prime signs themselves. For $B=16,384$, $R_0=B+32$ define $2B-1$ columns
$$
             C_j(y)=f_{j+yB}+f_{j+(y+1)B},\quad 0\le y<R_0 .
$$
Every length-$B$ consecutive window has rank $B$. The largest prime index is $(R_0+2)B-2=268,992,510$, with prime $5,762,600,141$. The proof uses the window starting at $b\bmod B$, which may lie wholly before the entrance, wholly after, or overlap it.

The [checker](gilbreath_eight_panel.cpp) sieves the odd primes and stores the columns in packed bits. Insert each column with timestamp $j$. At a common leading bit keep the newer vector as pivot and XOR it into the older, continuing with the older timestamp. For any fixed cutoff the subset of vectors on or after that cutoff preserves its span through each operation. Either both vectors are retained by the cutoff, only the unchanged newer one is, or neither is. At the end the surviving pivots have distinct leading bits. Counting timestamps in the current window thus gives exactly its rank.

~~~sh
c++ -O3 -std=c++17 gilbreath_eight_panel.cpp -o /tmp/p8
/tmp/p8 16384 32
~~~

**What remains open.** Combining the marker inequality in [the twin-path result](GILBREATH-TWIN-PATH.md) with this bound forces at least 16,380 separate large-mass windows and removes its restriction $u\le B$ at the new cutoff. Neither the number of windows nor the rank adds that many losses to one winner. The [all-depth parity lift](GILBREATH-ORIENTATION-LIFT.md) explains why the signs alone can support complicated free turns.
