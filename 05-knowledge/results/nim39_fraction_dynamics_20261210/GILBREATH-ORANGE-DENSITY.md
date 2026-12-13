# Almost every large prime starts a growing triangle of separated orange cells

**PROVED for the consecutive primes.** Write $p_j$ for the $j$th prime. Start at a prime $p_n\in[X,2X]$ and take $R$ actual half-gaps
$$
a_{0,i}=(p_{n+i+1}-p_{n+i})/2,\qquad 0\le i<R.
$$
Set $a_{t+1,i}=|a_{t,i+1}-a_{t,i}|$ for as long as both parents exist. Thus the whole downward triangle has cells $0\le t<R,\ 0\le i<R-t$. Orange in the photograph means $a_{t,i}\ge2$. [Photograph and normalization](GILBREATH-PHOTO-INVERSE.md)

Fix $0\le\beta<1$. Use natural logarithms and write
$$
L=\log X,\quad \ell=\log L,\quad u=\log\ell,\quad
R=\left\lfloor\frac{(1-\beta)\ell}{u+\log u}\right\rfloor,\qquad M=\lfloor L^\beta\rfloor .
$$
For a proportion tending to one of these starting primes, **all the cells in this triangle and the additional value zero are pairwise more than $M$ apart**. In particular the entire triangle is orange. Any fixed $c>0$ with $c+\beta<1$ allows the simpler side length $\lfloor c\ell/u\rfloor$. The asserted scale is a lower bound on how deep this happens. Its optimal order is open.

The [lacunary consecutive-prime construction](GILBREATH-FIGURATE-PRIME-CHAMBERS.md) produces exceptional increasing and decreasing blocks with specified divisibility. Here we allow every ordering and obtain simultaneous separation at increasing depths for almost every start. This pushes on the top side of the proposed staircase. It leaves open the exclusion of orange at depths comparable to the distance from the prime 3.

## Two consequences for the cover and the comparisons

Put $P=\pi(2X)-\pi(X)$ and $r=R-1$. Among the $P+O(1)$ columns starting in $[X,2X]$, at least $(1-o(1))P$ are orange at **every** depth through $r$. Hence their union accounts for at least $(1-o(1))RP$ distinct orange cells. The depth of the deepest orange in the first $N$ half-gaps is therefore at least $(1-o(1))\log\log N/\log\log\log N$ by taking $\beta=0$ and, for example, $X=N$. The prime number theorem ensures all the short windows used there fit inside the prefix.

For a cover by ordinary top-attached staircases, count a piece of width $w$ as the cells over the subintervals of $w$ consecutive top sites. Its rows have widths $w,w-1,\ldots,1$. **The sum of the areas of the pieces, counting overlaps, must be at least $(1-o(1))(2R-1)P$** even if only the orange cells at depth $r$ in that horizontal range must be covered. Indeed a piece covers $(w-r)_+$ of that row. For $w>r$,
$$
\binom{w+1}{2}-(2r+1)(w-r)=\frac{(w-2r)(w-2r-1)}2\ge0 .
$$
The factor $2r+1$ is optimal for covering a long solid row alone. Take successive pieces of width $2r+1$ with starts spaced $r+1$ apart. This sharpness concerns the row cost with no other geometric restrictions. The lower bound applies also if every piece has to fit inside a prescribed outer diagram.

On these same prime triangles there is a canonical tournament with cells as vertices. Orient from larger measured height to smaller. It is transitive, and the rank order retains every sign in the absolute-difference computation. For $\beta>0$ these comparisons survive **all simultaneous real perturbations** of each initial half-gap by at most $M/2^{R+1}=(\log X)^{\beta-o(1)}$. A depth-$t$ error is at most $2^t$ times the maximum input error, by the triangle inequality. The error in a comparison is at most $2^R$ times the input error. Thus the same signed linear formulas hold throughout this neighborhood. Tied configurations outside the theorem's typical set require an explicit tie mark. The order alone loses integer amplitudes and cannot predict collisions with cells outside the window.

## A uniform bound on prime tuples

Set $B=\sqrt u$, $H=\lceil BRL\rceil$ and $k=R+1$. We first prove that for **any** distinct offsets $h_0,\ldots,h_{k-1}$ in $[-H,H]$ the number of integers $b\in[X,3X]$ with all $b+h_i$ prime is
$$
\ll X\left(\frac{C k u}{L}\right)^k,                                      \tag{1}
$$
with absolute constants for all sufficiently large $X$. The dependence on the growing $k$ matters.

Use primes $q$ between $z=\ell^2$ and $Y=X^{1/(32k)}$, and let $\nu(q)$ count the distinct forbidden residues $-h_i\bmod q$. In this range $q>2k$ and $b+h_i>q$. Apply the arithmetic large sieve at $Q=\lfloor\sqrt X\rfloor$. The count is at most a constant times $X$ divided by
$$
\sum_{\substack{d\le Q\text{ squarefree}\\ q\mid d\ \Rightarrow\ z<q\le Y}}
  \prod_{q\mid d}\frac{\nu(q)}{q-\nu(q)} ,
$$
where $q$ ranges over primes. This follows by retaining just these moduli in [Montgomery and Vaughan, *The large sieve*, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2). The denominator of each weighted term there is $O(X)$ for $d\le Q$. Additional missing residues could only strengthen the bound.

Without the size cutoff the sum is $Z=\prod_{z<q\le Y}(1-\nu(q)/q)^{-1}$. Its normalized weights are the probabilities of squarefree products formed by including each prime $q$ independently with probability $\nu(q)/q$. Their expected log product is at most $k\sum_{q\le Y}(\log q)/q\le 2k\log Y=L/16$. By Markov's inequality at least half the mass remains for $d\le Q$. [Mertens estimates, equations (6) and following](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf#page=2)

Each residue collision costs at most one per colliding pair. A nonzero difference of offsets has at most $\log(2H)/\log z$ prime factors above $z$. Consequently
$$
\sum_{z<q\le Y}\frac{k-\nu(q)}{q}
 \le \binom{k}{2}\frac{\log(2H)}{z\log z}=o(k).
$$
Here $\log(2H)=O(\ell)$ and $k=O(\ell/u)$. The second Mertens estimate gives
$$
\log Z \ \ge\ \sum_{z<q\le Y}\frac{\nu(q)}q
 \ \ge\ k\log\frac{\log Y}{\log z}-O(k).
$$
Together these estimates give (1). Discarding all primes up to $H$ would cost $\log H$ in place of $\log z$, losing a factor close to two in the attainable leading constant for $R$.

## Freezing all but one endpoint

Discard starting primes for which $p_{n+R}-p_n>H$. The sum of these spans over **all** starts in $[X,2X]$ is $O(RX)$, since each gap is used at most $R$ times and the last prime needed is below $3X$ for large $X$ by the prime number theorem. The discarded fraction is $O(1/B)$.

A cell $(t,i)$ depends on the ordered prime interval $[i,i+t+1]$ within the block. For two distinct cells their intervals differ. An extreme endpoint of their union belongs to just one interval. For comparison with zero either endpoint of the cell works. Freeze every other prime position relative to one of the other primes $b$. The other cell now has fixed height. In the selected cell the free endpoint changes just its first or last half-gap. That gap is an injective affine function of the free offset. Its path to the specified cell consists of $t$ folds $x\mapsto|x-a|$ with fixed $a$. Consequently at most $2^t$ offsets can give any prescribed final value. This argument applies even if the free endpoint is internal to the full block of $R+1$ primes.

Fix the pair, the free endpoint and the anchor by their indices. The remaining $R-1$ offsets form a sorted subset of $[-H,H]\setminus\{0\}$. There are at most $\binom{2H}{R-1}$ choices. A comparison within distance $M$ permits at most $(2M+1)2^R$ choices of the missing offset. Every actual exceptional block is counted in this way. For each choice use (1), allowing even tuples with intervening primes. There are $O(R^4)$ comparisons, including zero. Dividing by the number of starting primes, the exceptional fraction on the retained short spans is
$$
\ll R^4 L \binom{2H}{R-1}(2M+1)2^R
         \left(\frac{C k u}{L}\right)^k .
$$
Since $\binom{2H}{R-1}\le (C'BL)^{R-1}$ and $k=R+1$, its logarithm is at most
$$
-(1-\beta)\ell + R\big(u+\tfrac12\log u+O(1)\big)+O(u).
$$
Here $\log(ku)\le u+O(1)$. The chosen denominator $u+\log u$ leaves a saving tending to infinity. Adding back the $O(1/B)$ discarded fraction proves the result.

The proof uses an upper bound on prime tuples, so it never asks for a prime to occur at a prescribed offset. The long-range question about the wall is opposite in direction. The growing triangles here usually contain no small values at all, while much deeper rows would have to shed *every* large value near the left endpoint.
