# A sieve for the actual Hamilton counts in a binary address block

**PROVED.** There is an absolute $\eta>0$ with the following properties. Write $\operatorname{rough}_z(n)$ for having no prime divisor $\le z$, and $\Omega$ for the number of prime factors with multiplicity. All counts here are ordinary directed Hamilton path counts.

1. **Inside every complementary block.** Take any sufficiently large $D=2^k$ and any two fixed upper addresses. In the [one-candidate construction](chan-pak-candidates-p23-and-xor.md), even prescribing $\operatorname{popcount}(v)=\lfloor k/2\rfloor$ on the variable suffix, at least $\gg D/k^{5/2}$ sites give $\operatorname{rough}_{D^\eta}(L(L+2))$. Alternatively prescribe $7\parallel L$ and $\operatorname{rough}_{D^\eta}((L/7)(L+2))$. The latter assertion also holds with the prescribed factor seven on the upper count. Without a weight constraint the lower bound is $\gg D/k^2$.
2. **Near every large target.** For any fixed $0<\epsilon<1/10$, on each side of every sufficiently large $X$ there is a literal one-arc pair within $X^{3/10+\epsilon}$ with **both** counts free of prime factors up to $X^{c_\epsilon}$, $c_\epsilon>0$. The version with one prescribed factor seven holds as well. Hence the total number of prime factors is bounded in terms of $\epsilon$ alone.
3. **One common word for the two target families.** On each side within $X^{1/2+\epsilon}$ there is a count $P$ with $7P$ also realized, such that $P$ has no prime divisor up to $X^{c_\epsilon}$. The same word supplies another one-arc pair $B,B+2$, both free of primes up to the same cutoff, with $B=(71/27)X+O(X^{1/2+\epsilon})$.
4. **Why long Collatz runs cannot suffice.** For primes $p\in[X,2X]$ the fraction for which **either** $p$ or $7p$ occurs at either end of the six-site switch with $D\mid a+b+1$ is $O(\log X/D)$ for dyadic $2\le D\le X^{1/4}$. Thus, outside a relative density-zero set, any such hit has initial odd run at most $\log_2\log X+\omega(X)$ for any function $\omega(X)\to\infty$.

The earlier [fixed-gap sieve](../05-knowledge/results/chanpak_prime_parity_inverse_20261122/FIXED-GAP-SIEVE.md) had a subpower cutoff from independent digits, with a repunit obstruction to upgrading that argument. The [affine sieve](../05-knowledge/results/chanpak_affine_sieve_metagraph_20261122/AFFINE-SIEVE.md) gets bounded almost primes for a different family. The new input here is a uniform estimate for the **interactions** of digits, even with arbitrary linear phases and a quadratic in the address. This also explains why the large-block uniqueness result leaves an exact-integer problem. Neither a logarithmic-depth residue construction nor bounded $\Omega$ implies the [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## 1. A digit estimate uniform in all the exterior bits

Let $v=\sum_{i=0}^{n-1}v_i2^i$ be uniform on $0\le v<2^n$. Put
$$f(v)=\sum_{i<j}v_j(1-v_i)\big(2^{j-i-1}+[j=i+1]\big).$$
This is exactly the earlier prefix recurrence, with one extra unit for each adjacent 10. Write $e(x)=\exp(2\pi ix)$ and $\|x\|$ for distance to the nearest integer.

**Lemma.** For some absolute $c,C>0$, all odd $q>1$, $(b,q)=1$, $n\ge C\log(2q)$ and arbitrary real $\beta,\lambda_i$,
$$\left|\mathbb E_v e\left(\frac bq f(v)+\beta v^2+\sum_i\lambda_i v_i\right)\right|\le 2^{-cn}.$$
In particular one may fix the bits above and below a free interval in a longer word. In $f$ this adds only constant and linear terms. In a complementary pair $f(v)+f(2^n-1-v)$ the quadratic coefficients are doubled, harmless for odd $q$.

### Two directions of reading a word

Use disjoint groups of free bits $X,Y$ and fix all others. By Cauchy–Schwarz in $Y$, the squared absolute mean is at most
$$\mathbb E_{X,X'}\prod_{i\in Y}|\cos(\pi C_i)|,$$
where $C_i$ is the coefficient of $v_i$ in the difference of the phases at two independent copies $X,X'$. Indeed all terms quadratic in $Y$ cancel and averaging the remaining independent bits gives the product. All linear twists drop out of the coefficients. We use $|\cos(\pi t)|\le\exp(-2\|t\|^2)$.

Suppose $q\ne3$. Put $Q=q/\gcd(q,3)>1$, $r=\lceil\log_2Q\rceil$. From low to high pack as many groups
$$X_s\ (r\text{ bits}),\quad\text{one fixed bit},\quad Y_s\ (r+1\text{ bits}),\quad\text{one fixed bit}$$
as fit. For $i$ in a given $Y_s$, with $j$ indexing the $X$ sites and $\Delta_j=X_j-X'_j$, the coefficient modulo one has the form
$$C_i=A_s2^i-\frac{b}{q}\sum_{j>i}\Delta_j 2^{j-i-1}.$$
Here $A_s$ absorbs the terms from the lower sites, where negative powers of two in the rational phase can be read as modular inverses, and the entire $\beta v^2$ interaction. The fixed bits remove all adjacency corrections. For the first $r$ places of this $Y_s$,
$$2C_i-C_{i+1}\equiv-\frac{3b}{q}\sum_{j>i}\Delta_j 2^{j-i-2}\pmod1.$$
The coefficient 3 arises by subtracting the two opposite shifts. This elimination kills the forward terms **exactly**, even at irrational $\beta$.

Read these $r$ differences from high to low. They are consecutive doublings of $t_s/Q$, where $t_s$ depends only on $X_{s+1},X'_{s+1}$ and higher groups. Conditional on these higher groups and $X'_{s+1}$, its dependence on $X_{s+1}$ is an invertible affine function modulo $Q$ of an ordinary $r$-bit integer. Each atom thus has mass $\le 2/Q$. By $(2x-y)^2\le5(x^2+y^2)$ the cosine product for this group is at most
$$G(t_s)=\exp\left(-\tfrac15\sum_{j=0}^{r-1}\|2^j t_s/Q\|^2\right).$$

Its conditional mean is at most $2^{-c_1 r}$ for an absolute $c_1>0$. In fact, each change of digit in the first $r$ bits of $t/Q\in[0,1)$ costs at least $1/16$ in the sum of squares. Those $r$-bit prefixes are distinct as $t$ runs modulo $Q$. Summing by the number of changes gives the bound $4(1+e^{-1/80})^{r-1}/Q$. This decays exponentially. For the finitely many smaller $Q$, at least one nonzero residue always occurs with probability at least $2^{-r}$ and has $G<1$.

Discard the topmost $Y$ group, which has no group above it to randomize the phase. Average the bounds from **bottom to top**. Each $X_{s+1}$ can be integrated out because none of the later bounds depends on it. There are $\gg n/r$ useful groups, proving the lemma.

### The conductor-three exception

At $q=3$ take $X$ at positions $3s$ and $Y$ at $3s+1$. Modulo 3 the long-range kernel $2^{|i-j|-1}$ is $2^{i+j-1}$. So
$$C_{3s+1}=A2^{3s+1}-b\Delta_{3s}/3\pmod1.$$
The second term comes solely from the extra adjacency unit. For disjoint consecutive pairs $s,s+1$, the combination $8C_{3s+1}-C_{3s+4}$ cancels $A$. Independently for each pair it has norm $1/3$ with probability bounded below, for example when the two differences are 1 and 0. On that event the two squared norms sum to at least $1/(9\cdot65)$. The same cosine bound gives exponential decay. Without the distance-one correction the long-range matrix alone would lose this argument at 3.

## 2. Sieving the complementary block

Here is the analytic input used below. The [fundamental lemma of the combinatorial sieve, conditions C1 and C2](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf) gives the following consequence for a finite list of objects, with repetitions counted. Suppose the proportion meeting all the bad conditions at primes dividing a squarefree $d\le R$ is $g(d)+r_d$, with $g$ multiplicative and $0\le g(p)<1$, $g(p)=s/p+O(1/p^2)$ away from fixed exceptions. Then the proportion avoiding all those primes up to $R^{1/u}$ is $\asymp(\log R)^{-s}$ for sufficiently large fixed $u$ if $\sum_{d\le R}|r_d|=o((\log R)^{-s})$. Indeed the product requirement and size of the main term follow by Mertens' estimate $\sum_{p\le x}1/p=\log\log x+C+O(1/\log x)$. Take $u$ large enough to make the relative sieve error below $1/2$. Counting objects rather than distinct integer values is allowed since the inclusion-exclusion inequalities sum over individual objects.

Use $a=Du+v$, $b=Dw+D-1-v$, $D=2^k$, with $0\le v<D$. By the formula for $L$, the nonlinear digit part is $58 f(v)$ plus an ordinary quadratic in $v$ and linear digit terms. For odd $q>1$ coprime to 29 and $q\le 2^{c_0 k}$ with $c_0$ small enough, every nonconstant character of $L\bmod q$ satisfies the lemma at its reduced conductor. This remains true multiplied by any linear phase in the bits, in particular a Fourier character of $v\bmod29$ or of the weight.

Choose $v\bmod29$ so that neither count vanishes mod 29. Indeed $L\equiv m^2+m+28-(2a-m+2)^2$ excludes at most four choices. In the central weight layer a positive fixed fraction of the layer lies in the chosen class. Reserve 28 disjoint bit pairs at places $28i,28i+1$ for $0\le i<28$ and insist on one one in each. Changing the selected bit adds 1 modulo 29, so a single placement suffices for each assignment of the other bits of weight $\lfloor k/2\rfloor-28$. Their count is $\gg 2^k/\sqrt k$. Without fixing weight the class has $\asymp 2^k$ sites. Trim at most two sites for positivity.

By finite Fourier inversion, within this restricted sample the probability of any given $L\bmod q$ is
$$1/q+O(\sqrt k\,2^{-c k})$$
after reducing $c$ if necessary. The normalized Fourier coefficients of each equality constraint have absolute sum one, using the weight modulo $k+1$. The trivial character of $L$ gives the exact restricted mass.

For the ordinary pair, fix $L\equiv2\bmod3$ and $L\equiv1\bmod49$. For the prescribed seven use $L\equiv7$ or $L\equiv5\bmod49$ as appropriate, leaving the mod 3 condition unchanged. These choices cost a fixed factor, and the cofactor after division by seven is a unit at seven. Both heights are odd. Sieve at all remaining primes, with $g(p)=2/p$, omitting $2,3,7,29$. By CRT the error at $d$ is $O(2^{\omega_0(d)}\sqrt k\,2^{-ck})$, where $\omega_0$ counts distinct prime factors. This is summable with an exponentially small total up to $R=2^{\delta k}$ for some absolute $\delta>0$, even using $2^{\omega_0(d)}\le d$. The sieve proves assertion 1. The [interlacing theorem](chan-pak-candidates-p23-and-xor.md) makes all these pairs distinct within this block.

For assertion 2, start from the good block in the [three-tenths proof](chan-pak-uniform-three-tenths-window.md). Its crossing is interior with room $X^{1/10-o(1)}$ in both directions, and each step has size $X^{3/10+o(1)}$. Use the increasing arm there and take the last site below and the first above $X$, skipping a possible equality and leaving two further sites of clearance. On each side take an aligned subblock of size $2^{\lfloor(\epsilon/2)\log_2 X\rfloor}$ among the next three such lengths. These are again complementary blocks. The entire pair stays on the requested side, with total distance $\le X^{3/10+\epsilon}$ for large $X$. Apply assertion 1. In fact this gives $\gg X^{\epsilon/2}/(\log X)^2$ distinct pairs per side without a weight condition. A number $\ll X$ with all prime divisors $>X^{c_\epsilon}$ has $\Omega\le 2/c_\epsilon$ for large $X$.

## 3. Exactly seven times the same count and a second switch with coefficient 23

Use the [paired septuple cores](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md) and the [protected bridge](../05-knowledge/results/chanpak_fixed_width_from_below_20261202/README.md). For **every odd address** $U$ these realize
$$P=38+27U+11f(U),\quad 7P,\qquad B=60+71U+23f(U),\quad B+2.$$
These are different tournament constructions sharing a word. In particular $23P-11B=214-160U$. This is a second way to keep the address. Knowing both heights determines the input exactly.

Take $r=\lceil(1/2-\epsilon)\log_2 X\rceil+C_*$ and $n=\lfloor2\epsilon\log_2 X\rfloor-2C_*$ for a large absolute constant $C_*$. Allow $n$ consecutive bits to vary in
$$U=2^r(2^n A+v)+2^r-1,\qquad 0\le v<2^n.$$
Since trailing ones cost zero, $0\le f(U)\le U/2^r$. The bound $f(t)\le t$ follows by the prefix recursion with the stronger $f(t)\le(t-1)/2$ on odd inputs. As $A$ varies, the left ends of the linear ranges for $38+27U$ have spacing $27\cdot 2^{n+r}$. Both this spacing and the correction $11f(U)$ for $U\le X$ are below $X^{1/2+\epsilon}/10$ for $C_*$ large. Hence on either requested side we can place an entire block in the claimed window by taking its linear left end within one spacing of the midpoint. The displayed elimination identity also gives the claimed estimate for $B$.

For every odd $q\le 2^{c_0 n}$ the pair $(U,f(U))$ is uniform modulo $q$ with error $O(2^{-c' n})$ per residue. For characters nontrivial in the second coordinate this follows from the lemma. The first coordinate alone is a progression of unit step modulo $q$ up to invertible scaling, hence has individual residue error at most $2^{-n}$. Equivalently one can invert the second variable first with an indicator on the first variable.

Fix $(U,f(U))\equiv(4,0)\bmod (3\cdot5\cdot7\cdot11\cdot23)$. This is compatible with odd $U$ and even $f(U)$. The three forms $P,B,B+2$ at these residues are represented by $146,344,346$, all units at those five odd primes. For each remaining odd prime $p$ the two coefficients of $(U,f)$ in $P,B$ give a matrix of determinant $-160$. The forbidden lines $P=0$, $B=0$, $B=-2$ cover exactly $3p-2$ points of the $p^2$ possibilities. Thus $g(p)=3/p-2/p^2$. Again the errors are summable to a positive power of $2^n$, using even $d^2$ classes per modulus. This proves assertion 3 and gives $\gg_\epsilon X^{2\epsilon}/(\log X)^3$ distinct **joint** outputs, since $(P,B)$ recovers $U$.

Shorten the block to get injectivity for $P$ alone. Write $T=2^n$ and $R(v)$ for the $n$-bit reversal. The recursion gives
$$f(U)=f(A)+A(T-1-R(v))+f(v)+(A\bmod2)[v<T/2].$$
For distinct $v$ the reversal changes by at least one. To guarantee dominance over the linear variation $27\cdot 2^r T$ one would need $A$ larger than a constant times $2^r T$. This need not hold at the displayed scales. Instead, for a single-height lower bound use $n=\lfloor\epsilon\log_2 X\rfloor-2C_*$ and the same $r$. Then $2^r T\le 2^{1-C_*}\sqrt X$, $A\sim X/(27\cdot 2^r T)$, so $11(A-T-1)>27\cdot 2^r T$ for $C_*$ large. This gives $\gg_\epsilon X^\epsilon/(\log X)^3$ **distinct** $P$ on each side, with all the same properties.

## 4. A logarithmic cutoff on useful odd runs

Suppose an endpoint is $p$ or $7p$ for a prime in $[X,2X]$. Then $1280ab\le14X$. Choose the smaller address $a\ll\sqrt X$, handling both orders in the count formula. The other satisfies $b\ll X/a$ and $b\equiv-1-a\bmod D$. Enlarge this progression to $b=b_0+Dv$ with $0\le b_0<D$ and $0\le v<2^n$ where $2^n\asymp X/(aD)$, rounding up to include all candidates. Here $n\gg\log X$ since $D\le X^{1/4}$. Artificial sites can be included for the upper bound.

For either chosen endpoint the nonlinear term is now **one** copy of $29f(v)$ up to constant and linear digit terms. Apply the lemma and the one-dimensional upper sieve with $g(\ell)=1/\ell$ away from $2,3,7,29$. Every true target survives sieving to a small fixed power of $X$. Thus each progression contributes $O(X/(aD\log X))$ potential hits. Summing gives $O(X/D)$, proving assertion 4 by the prime number theorem. For the statement with $\omega(X)$, round the threshold down to a dyadic value and cap at $X^{1/4}$. Divisibility by a larger power of two implies divisibility by this one.

**What remains open.** The large-block route gives many almost primes but cannot hit most prescribed primes. The marked [logarithmic-width construction](chan-pak-neighboring-fibers.md) can reach every residue. Neither controls the integer quotient when the desired residue is a given prime. A stronger target would be a lower bound for the number of exact addresses, allowing short runs and multiple cores. The sieve never assumes that a positive fraction of its survivors are prime.

**FINITE-EXACT companion.** Run `python3 -B 04-computation/experiments/chan_pak_carry_sieve.py`. The [script](../04-computation/experiments/chan_pak_carry_sieve.py) checks the elimination identities, both exceptional and ordinary conductors, and exhibits actual simultaneous outputs. The analytic estimates use no empirical cutoff.

Among the 10,000 odd addresses $1\le U<20000$ there are 15 where $P,B,B+2$ are all prime. The first is $U=1501$ with $f(U)=402$. Independent path enumeration on the four actual boards gives
$$44987,\quad314909=7\cdot44987,\quad115877,\quad115879.$$
The literal bridge at the last two counts is the reversal of core edge $\{3,6\}$ in zero-based indexing. The finite test also checks all digit pairs in a 16-bit block, the elimination at odd moduli through 129 and the three-form local factors at odd primes below 100.
