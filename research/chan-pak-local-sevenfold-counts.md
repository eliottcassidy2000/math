# Distinct exact sevenfold partners in every short interval

**PROVED.** There are absolute constants $C,A>0$ such that for all sufficiently large $X$ and $C\sqrt X\le W\le X/2$ there are at least
$$\boxed{\displaystyle\gg\frac{W^{5/4}}{\sqrt X\,(\log X)^A}}$$
**distinct integers** $P\in[X,X+W]$ for which both $P$ and $7P$ are ordinary Hamilton path counts. In particular every such square-root interval contains $\gg X^{1/8}/(\log X)^A$ distinct exact pairs.

For fixed $0<\epsilon<1/2$ and $W\ge X^{1/2+\epsilon}$ in this range, the same bound with a constant depending on $\epsilon$ holds with $P$ free of prime factors $\le X^{c_\epsilon}$, for some $c_\epsilon>0$. A common word still supplies a second pair $B,B+2$ with the same roughness. For $W\asymp X$ this gives exponent $3/4$ for distinct, simultaneously sieved sevenfold partners. Applying the statement to an interval ending at $X$ gives the left-side version with an adjusted absolute constant.

The [original count theorem THM-5141, parts B2, D and E](../01-canon/theorems/THM-5141-one-apex-counts-three-quarters-exponent-reversal-graph-energy.md) bounds collisions for ordinary one-apex words with a long common prefix. We import only its **B2 reversal sum**. Two new ingredients are the supply of addresses in a prescribed interval and a shorter portion of each collision line. Merely inserting a thin set into a global energy bound would lose the gain at square-root length. Compare [THM-4886's rational-frequency estimates](../01-canon/theorems/THM-4886-one-apex-exponential-sums-bilinear-weyl-bound.md) with the [carry sieve](chan-pak-carry-sieve.md), which we use for the small conductors and the additional forms.

## 1. Supply the right number of words

Use positive odd words $U$ and the [paired cores](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md) giving $P,7P$ for
$$P=38+27U+11f(U),\qquad B=60+71U+23f(U).$$
Here $f$ is the weighted inversion sum from the carry sieve. For $U=2^s V+Z$, $0\le Z<2^s$, $s\ge1$, let $R_s Z$ reverse its $s$ bits including leading zeroes. Put $c_Z=38\cdot2^s-11(1+R_s Z)$ and $\delta_Z=[Z<2^{s-1}]$. The recurrence gives the exact formula
$$P=c_Z V+38+27Z+11(f(V)+f(Z)+(V\bmod2)\delta_Z). \tag{1}$$
In particular $27\cdot2^s\le c_Z\le38\cdot2^s$ and $0\le f(y)\le y$.

Take $C=2^{13}$, $n=\lfloor\log_2 X\rfloor+1$, $D=2^s$ the least dyadic integer $\ge1024X/W$, and $K=2^w$ the largest dyadic integer $\le W/(1024D)$. For **each odd suffix** $Z<D$ use
$$A_Z=\left\lfloor\frac{X+W/3}{K c_Z}\right\rfloor,\qquad V=K A_Z+x,\qquad 0\le x<K.$$
Thus $U$ is the concatenation of $A_Z,x,Z$ in $n$ bits with leading zeroes allowed. Indeed $U\asymp X$ and $U<2^n$. There are $\asymp W$ such words and they are distinct. In (1) the leading term differs from $X+W/3$ by at most $38DK\le38W/1024$. The remaining positive terms are bounded by $49+38D+11X/D<W/10$ for large $X$ by the choice of $C$. Thus every one lies in the target interval.

The prefix $A_Z$ has bounded multiplicity. As a function of the integer $R_s Z$ the expression inside the floor has derivative $\asymp X/(KD^2)\asymp1$, uniformly, and the reversal is injective. In detail, $KD^2\le WD/1024\le 2X$ gives derivative at least $11/(2\cdot38^2)$, hence multiplicity at most 263. Also $2^{n-w-s}\asymp D$.

Remove words with a run longer than $R=\lceil12\log_2 n\rceil$ in any one of the three pieces. In any $l$-bit field there are at most $2l\,2^{l-R}$ such strings by a union bound. Using bounded prefix multiplicity, the total loss is $O(Wn^{-11})$. All remaining words have runs of length at most $3R$, including across boundaries.

For the sieved version, $K\gg W^2/X\gg X^{2\epsilon}$. Before removing long runs, use the joint $(U,f(U))$ estimate and three-form sieve from [section 3](chan-pak-carry-sieve.md) separately for each fixed $A_Z,Z$. It applies unchanged because $U$ is affine in $x$ with dyadic slope and the terms of $f(U)$ outside $f(x)$ are affine in the free bits. The cutoff can be taken to be $X^{c_\epsilon}$ uniformly. Thus at least $\gg_\epsilon W/n^3$ words remain after both restrictions. Denote either surviving family by $\mathcal W$.

## 2. Each collision line spends little time in the interval

Now $t,s$ denote the **actual longest** common prefix and suffix lengths of a colliding pair of distinct words in $\mathcal W$, independent of the choices in step 1. We count only collisions with at least
$$t_0=\left\lceil\frac n2-\frac{\log_2 W}{4}\right\rceil$$
common initial bits. Since both words are odd, $s\ge1$. Write $U=A|x|Z$, $U'=A|x'|Z$, $w=n-t-s\ge1$, $d=x-x'$, $e=R_w x-R_w x'$. Both differences are odd. Also $A\asymp2^t$ since $U\asymp X$ and $t\ge t_0$ grows.

By (1) and
$$f(2^w A+x)=f(A)+A(2^w-1-R_w x)+f(x)+(A\bmod2)[x<2^{w-1}],$$
the equality of counts requires
$$c_Z d-11A e=\Gamma,\qquad |\Gamma|\le 33\cdot2^w.$$
For fixed $x,x'$ this right side depends only on $A\bmod2$ and $\delta_Z$. In detail it is $-11$ times the difference of the values at $x,x'$ of
$$f(x)+(A\bmod2)[x<2^{w-1}]+\delta_Z(x\bmod2).$$

Since the two middle fields differ at both ends, the run restriction implies $|d|,|e|\ge2^{w-3R-1}$. If the window is longer than $3R+1$, look just below the differing leading bit. Within $3R+1$ further bits the larger word must have a one and the smaller a zero. Apply the same reasoning to the reversal. For shorter windows use oddness. The equation then gives $|t-s|=O(\log n)$ by bounding each term by the other plus $|\Gamma|$. In particular both terms dominate $|\Gamma|$ for large $n$ and $d,e$ have the same sign.

Fix $t,s,x,x'$ and one of the four choices of the extra bits. Two solutions differ by
$$\Delta c_Z=11j\,e/g,\qquad \Delta A=j\,d/g,\qquad g=\gcd(|d|,|e|),\quad j\in\mathbb Z,$$
since $c_Z$ runs on a progression of step 11. An integer $c_Z$ specifies at most one $Z$. Thus the two coordinates move in the **same direction**. For $M=\max(|d|,|e|)/g$, the corresponding products $2^w A c_Z$ differ by at least
$$\gg 2^{w+\min(s,t)} |j|M.$$
This follows by taking the larger of the two coordinate changes and multiplying by the smaller available scale. The product has no cancellation in this direction.

By (1) and $V=2^w A+x$, any such product lies within $O(2^{w+s}+2^{w+t})$ of $[X,X+W]$. Dividing the resulting interval length by the last spacing shows that the number of solutions for this middle pair, including all bit choices, is at most
$$\ll n^{O(1)}\left(1+\frac{W}{2^{(n+w)/2}M}\right). \tag{2}$$
Here $2^{|s-t|}$ is polynomial in $n$. This is where the short target interval saves a factor on the long arithmetic progressions.

## 3. Sum the prices

The imported reversal estimate is $\sum_{x,x'}1/M\ll w\,2^{3w/2}$ over the odd pairs in a $w$-bit field. Therefore for fixed $t,s$ the number of ordered collisions in (2) is at most
$$\ll n^{O(1)}(4^w+W\,2^{w-n/2}).$$
Now $w\le n-2t_0+O(\log n)\le(\log_2 W)/2+O(\log n)$, so both terms are $O(Wn^{O(1)})$. Summing over $t,s$ costs only $n^2$. Diagonal pairs cost $O(W)$.

Group by the initial $t_0$ bits and the value of $P$. The last bound controls the sum of squared group sizes. Cauchy–Schwarz gives $\gg_\epsilon W/n^{O(1)}$ nonempty groups even in the sieved version. Each value occurs in at most $2^{t_0}\ll\sqrt X/W^{1/4}$ groups. This proves the claim.

**Boundary.** We keep the count of distinct values after discarding the auxiliary bridge $B$. A prime can still be absent from the family. The lower bound is far short of one hit at a specified prime. In particular neither all pairs nor a positive density of primes follows.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_local_sevenfold.py` for the [integer replay](../04-computation/experiments/chan_pak_local_sevenfold.py). It probes the exact window placements, the signed collision lines and their product order. All 18-bit odd words starting with one give 1,109 unordered collisions, including 11 line classes with multiple points in the positive direction. The two placement tests have maximum prefix multiplicity 80 and 84, so a tentative cutoff of 10 would fail. The proof uses the derivative bound.
