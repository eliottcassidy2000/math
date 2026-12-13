# Consecutive primes force long disjoint pieces from shallow sixes

**PROVED.** Take the first $N$ gaps after prime 3. Fix $0\le\beta<1$, let $L=\log N$, $\ell=\log L$ (natural logs) and put
$$
  r=\left\lfloor\frac{(1-\beta)\ell}{\log2}\right\rfloor,\qquad
  C_\beta=\frac{(1-\beta)^2}{2\log2}.
$$
Choose any integer threshold $2\le h=h(N)\ll L^\beta$. Mark only the cells with $A(t,x)\ge h$, $1\le t\le r+1$, $0\le x<x+t+1\le N$, in the [half-gap convention](GILBREATH-DISJOINT-STAIRCASES.md). For fixed $h=3$ these include exactly the raw sixes and higher in those rows. Even **omitting the whole top row and every deeper row**, the number of interior cuts crossed by no marked base is at most
$$
 N\exp\left(-C_\beta\ell^2+O(\ell\log\ell)\right).
 \tag{1}
$$
In particular, for any $\delta>0$ all but $o(N)$ columns are forced into tiles of width at least $\exp((C_\beta-\delta)\ell^2)$ in **every** disjoint top-attached cover. Its triangular area is at least $N\exp(C_\beta\ell^2-O(\ell\log\ell))$. A two-layer cover of these shallow rows costs only $O(N(r+2))$ even if every cell is marked. None of these area statements imposes a sloping boundary.

The distinction matters for Gilbreath. A single deep survivor needs a path with small cumulative losses. A legal disjoint cut needs **two entire sequences of small readings**, one on each side. Neither event implies the other.

## Two arms suffice to test all crossings

**PROVED for any nonnegative tape.** At the cut between $g_{m-1}$ and $g_m$ arrange the crossing cells as
$$
 F(i,j)=A(i+j-1,m-i),\quad 1\le i\le m,\quad 1\le j\le N-m .
$$
Away from the edges $F(i,j)=|F(i-1,j)-F(i,j-1)|$. Thus there is no crossing of height at least $h$ iff the first row and first column of this rectangle are below $h$. The same test works truncated by $i+j-1\le r+1$ because the truncation contains both predecessors. This also gives an iff on an infinite half-line by testing all finite prefixes.

Read either arm from the common corner $B_0=|g_{m-1}-g_m|$. Write $v_0,v_1,\ldots$ for the gap sequence going outward from the cut on that side, so $v_0$ is one of the two central gaps. With $Y_j=(D^jv)_0$ we have
$$B_j=|B_{j-1}-Y_j|,\qquad j\ge1.$$
Consequently $0\le Y_j\le2(h-1)$ at every tested step if the cut is free. This is a necessary condition. Using the recursion with actual $B_{j-1}$ gives the exact test. For instance at $h=2$, a reading $Y_j=2$ is permitted only following a 1. In parity language the corner bit and the parities of $Y_1,\ldots,Y_j$ prescribe $B_j$ by XOR on a free cut. A parity match alone cannot certify clearance.

Given $v_0,\ldots,v_{j-1}$, the new $v_j$ reaches $Y_j$ by $j$ folds $u\mapsto|u-a|$ with the other input fixed. Thus at most $(2h-1)2^j$ integer choices are possible. Also
$$
 v_j\le\sum_{s=0}^j\binom js Y_s
 \le v_0+2(h-1)(2^j-1).
$$
The first bound follows by iterating $(D^sv)_{i+1}\le(D^sv)_i+(D^{s+1}v)_i$. This controls the diameter of the whole prime tuple using only the two central gaps. Both arms are essential for the constant in (1).

## Counting the free cuts

We adapt the [growing prime tuple argument](GILBREATH-ORANGE-DENSITY.md). Put $E=\exp(C_\beta\ell^2)$. Let $X=C N L$ be an upper bound on $q_N$ for large $N$ by [Chebyshev's theorem](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf). Discard cuts within $r$ columns of either end, and those with $g_{m-1}>E$. The former cost $O(r)$ and the latter $O(X/E)$ by telescoping the **consecutive** gaps. We can also discard $O(\sqrt X+r)$ cuts whose leftmost prime in the window is at most $\sqrt X$. These costs fit (1).

For a remaining free cut, there are at most $E$ choices for $g_{m-1}$, then at most $2h-1$ for $g_m$. Build the two arms through step $r$ independently for an upper bound. The number of ordered gap words is at most
$$
 E(2h-1)^{2r+1}2^{r(r+1)}. \tag{2}
$$
Each gives $k=2r+3$ distinct prime offsets starting at 0, of diameter $H=O((r+1)(E+h2^r))$. In particular $\log(2H)=O(\ell^2)$. The anchor is $q_{m-r-1}$. Counting the possible translates of a fixed word is allowed to ignore additional intervening primes. Each actual occurrence of that word and anchor determines its cut.

For clarity the changing range of offsets in the sieve is handled here. Uniformly for these words the number of eligible translates is
$$
 \ll X\left(\frac{C' k\log z}{\log X}\right)^k,\qquad z=\ell^4 .
 \tag{3}
$$
For $z<p\le W=X^{1/(32k)}$ let $\nu(p)$ count distinct forbidden residues of the anchor, the negatives of the offsets modulo $p$. The primes in the tuple exceed $W$. By [Montgomery and Vaughan, *The large sieve*, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2), divide $O(X)$ by the sum of $\prod_{p\mid d}\nu(p)/(p-\nu(p))$ over squarefree $d\le\sqrt X$ supported on these primes. At least half the untruncated product $\prod(1-\nu(p)/p)^{-1}$ survives. Indeed the normalized weights choose primes independently with probabilities $\nu(p)/p$. By [Mertens' estimates (6) and following](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf#page=2), the expected log product is at most $2k\log W=(\log X)/16$. Apply Markov's inequality. The residue collision penalty satisfies
$$
 \sum_{z<p\le W}\frac{k-\nu(p)}p
 \le\binom k2\frac{\log(2H)}{z\log z}=O(1/\log\ell)
$$
by factoring each nonzero offset difference. Hence the log of the untruncated product is at least $k\log(\log W/\log z)-O(k)$, proving (3).

Take logs of (2) times (3) divided by $N$. The result is bounded above by
$$
 C_\beta\ell^2+(\log2)r^2-2(1-\beta)r\ell
       +O(\ell\log\ell)
 =-C_\beta\ell^2+O(\ell\log\ell).
$$
This proves (1). The choice of $E$ balances the price of an unrestricted central gap against the discarded tail. Primality supplied the sieve and consecutiveness supplied the ordered windows with bounded total gap mass. A subsequence with the same mass bound would also suffice for this estimate.

## The geometric consequence

Partition the top columns at all free cuts, obtaining $J$ blocks of widths $w_i$ summing to $N$. Within each nonsingleton block every adjacent pair shares a marked base. By the [component criterion](GILBREATH-DISJOINT-STAIRCASES.md) its entire triangle is therefore forced, including any unmarked cells inside. Singleton blocks can be empty. The number of columns in short blocks of width below $B$ is at most $JB$. Apply (1) with $B=\exp((C_\beta-\delta)\ell^2)$. For the area use
$$
 \sum_{i:w_i>1}\binom{w_i+1}{2}\ge\frac{N^2}{2J}-J.
$$
Conversely put $d=r+2$. Pieces of width $2d$ starting at $0,d,2d,\ldots$ and clipped to $N$ cover every required base on two alternating layers. This gives the claimed upper bound.

Even a very small count of legal cuts can include infinitely many geometrically spaced ones. The estimate controls widths on a subpower scale and leaves open whether the infinite array has a final free cut. A linear-depth wedge violation also remains open. The inexpensive finite check of the arm criterion and concrete failed covers is in [gilbreath_disjoint_staircases.py](gilbreath_disjoint_staircases.py).
