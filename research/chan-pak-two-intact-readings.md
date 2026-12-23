# Two simultaneous readings of the same intact block

**PROVED.** A wedge selects pairs of independent readings at a prime. At a prime power the valuation of that wedge measures how far down the two readings can still disagree. This gives a simultaneous conditional version of the [intact growing-range sieve](chan-pak-conditioned-bridge.md#keeping-the-entire-left-block-intact), including singular pairs. The sample space counts one-apex words, with both joins using the **same** word.

## Additive and multiplicative arrows

Allow equal parents here, and keep the positive, labelled operation fibres of [THM-2422](../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md). The additive edge $d\to n$ remembers $n-d$. For $1<d<n$ the multiplicative incidence $d\mid n$ is equivalent to $d\mid n-d$. Thus the multiplicative edges are the additive edges whose other parent is a multiple of the named parent. The two directions are $(d,n)\mapsto (d,1+(n-d)/d)$ and $(d,c)\mapsto(d,d(c-1))$ at the level of parent pairs. If reading a factor backward from the answer, reverse that edge. Both original input-to-output relations increase the integer for factors greater than one. See [the strict convention](chan-pak-wedge-double.md#which-arrows-change) for the change at doubling. Reversal records the question being asked.

For an intact left tournament with $H$ Hamilton paths and $K=P(2)$ ordered two-slot covers, a right port $(b,v)$ produces $J=bH+2vK$. Thus the exact center $J=N$ is a summand split $x+y=N$ with two multiplicative lifts $bH=x,2vK=y$. Their parameters cannot be chosen independently. In particular, if two distinct right rows $(b_i,2v_i)$ have the same exact answer on one primitive left pair $(H,K)$, their difference must be $t(K,-H)$ with nonzero integral $t$. Their wedge is consequently $\pm tN$. Since $H$ is odd, $t$ is even. Hence
$$
             2N\mid b_1(2v_2)-b_2(2v_1).
$$
In particular if all $v_i\le\sqrt N$ and $0<b_i\le v_i$ then at most one distinct right port can work. The two products in the wedge are positive and at most $2N$. A zero wedge would mean proportional rows, which on a common nonzero answer would have to be identical. Here primitivity is over the integers, stronger than the finite sieve below.

## A two-coordinate density statement

Use strong one-apex words of chain length $n$ with $k$ fair contiguous interior letters and arbitrary fixed exterior with endpoint bits $1,0$. Let $\mathcal E$ be $G=1$ and $\gcd(H,K)$ avoiding all primes through $e^{\delta k}$. There are absolute $C,\delta>0$ so for $k\ge C\log(n+2)$, $1\le m\le e^{\delta k}$, $\gcd(m,6)=1$, and any $(h,w)\bmod m$ primitive modulo $m$ (meaning $\gcd(h,w,m)=1$),
$$
 \Pr\big(\mathcal E,\ (H,K)\equiv(h,w)\bmod m\big)
 =\frac{1+o(1)}{m^2}\frac6{\pi^2}
             \prod_{\ell\mid m,\ \ell\ {\rm prime}}(1-\ell^{-2})^{-1}.       \tag{1}
$$
The error is uniform. For nonprimitive residues this probability is exactly zero. In particular arbitrary unions of primitive cells admit the same relative estimate.

**Proof.** For $\ell>3$, $\ell\mid G$ implies $\ell\mid H,K$, by the triangular [profile test](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember). All primes of $G$ are at most $n+1$. At three the bad event is exactly $3\mid H$ and $K\equiv\pm H\bmod3$. The prime two never divides $H$. So it suffices to sieve these pair events.

We spell out the change in the Fourier argument since projecting two marginals separately would not give (1). For every sufficiently small absolute $\eta>0$ the explicit [intact filter proof](chan-pak-conditioned-bridge.md#keeping-the-entire-left-block-intact) gives exponentially small bias for every nontrivial character $\alpha H+\beta K$ of combined order $A\le e^{\eta k}$ prime to six. In detail put $a,b$ for the two orders, $A=\operatorname{lcm}(a,b)$. The four shift bases are $2,1/2,3/2,2/3$. If $b\ge A^{1/3}$ retain $3/2$, whose jump has order at least $b/O(1)$. Otherwise retain 2. Its ordinary jump has order at least $a/O(1)$ and the reverse two-slot contribution reduces this by a factor at most $b$, leaving at least $A/(O(1)b^2)$. The pivot and carry proof therefore applies to **arbitrary** coefficients. It needs only the order of the surviving jump to be a fixed power of $A$. If a character of $H\bmod 3$ is added, the extra periodic tail is killed by $S^2-1$ on separated sites, costing a bounded factor in the jump and the filter norm. For bounded orders the [independent slot switches](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places) give exponential cancellation of every nontrivial phase, including a pure character at three. Normalizing $K$ by a power of two does not change its odd character order.

It follows by Fourier inversion that the prescribed pair and any fixed finite list of the additional local tests have the uniform-residue probabilities with absolute error $O(e^{-ck})$ for an absolute $c>0$. This also holds for any one further moving test $\ell\nmid 6m,\ \ell\le e^{\delta k}$, with combined order at most $m\ell$ times a fixed factor. Shrink $\delta$ below $\min(\eta/3,c/4)$ before choosing the truncation. Dividing by the pair probability costs $O(m^2)$, and summing over all moving primes still gives $o(1)$ error. The tail of the model is bounded by $\sum_{j>R}j^{-2}$ past cutoff $R$. The product for the other places is $(2/3)\prod_{\ell>3,\ \ell\nmid m}(1-\ell^{-2})$ over primes, uniformly bounded below. This proves (1).

## Cramer's rule at the singular places

For two actual right ports assume $2v_1,2v_2$ are units modulo $m$. Divide the prescribed congruences $b_i H+2v_iK=z_i$ by $2v_i$ and write
$$
                   rH+K=x,\qquad sH+K=y .
$$
Put $d=\gcd(r-s,m)$. There are no solutions unless $d\mid x-y$. If compatible there are exactly $d$ solutions, since $(r-s)H=x-y$ determines $H$ modulo $m/d$ and then $K=x-rH$. The primitive count is
$$
                 d\prod_{\ell^a\parallel m} c_\ell .
$$
With $j=\min(a,\nu_\ell(r-s))$, the local survival factor is
$$
 c_\ell=
 \begin{cases}
 1 & \ell\nmid x,\\
 [\nu_\ell(x-y)=j] & \ell\mid x,\ j<a,\\
 1-1/\ell & \ell\mid x,\ j=a .
 \end{cases}
$$
Indeed when $\ell\mid x$ one needs $H$ a unit there. For $j<a$ the divided equation fixes it modulo $\ell$, while for $j=a$ it remains free. Multiply this count by (1) for the joint probability. In the nonsingular case the only forbidden primes are those dividing **both** targets and $m$. Thus at seven the joint primitive probability for targets $(7p,7p)$ and distinct slopes modulo seven is zero, while for $(p,7p)$ with $p\ne7$ the correction factor is $49/48$ relative to the unconditioned density times $m^{-2}$. A nonzero wedge as an integer is insufficient. For example $r=1,s=8,m=49$ has $j=1$. With $x=y=7$ it fails, whereas $x=7,y=14$ leaves all seven compatible pairs primitive.


## Two quotient symmetries and the three sequences

There is a direct model for the supplied numerical prefixes. This is an interpretation from their finite data. It need not be the original definition of those lists.

For odd $m>1$ consider formal pairs of all-unit rows with unit wedge, modulo simultaneous unit scaling. Their unique representatives are
$$
              (r,1),\quad(ts,t),\qquad r,s,t\in(\mathbb Z/m)^\times,
                 \quad r-s\in(\mathbb Z/m)^\times .
$$
The slopes cannot coincide even after reduction at one prime of $m$. The number of frames is
$$
  D=\varphi(m)^2\prod_{\ell^a\parallel m}\ell^{a-1}(\ell-2).
$$
Row exchange acts by $(r,s,t)\mapsto(s,r,t^{-1})$. Take the second involution to be relative inversion $t\mapsto t^{-1}$ or relative negation $t\mapsto-t$, keeping slopes fixed. Either commutes with row exchange. Both elements exchanging slopes act freely. Relative negation acts freely too. Relative inversion has $2^{\omega(m)}$ fixed scales, by the two choices of sign at each prime power.

Hence the invariant dimension of the rational permutation space under exchange and inversion, its complementary dimension, and the invariant dimension under exchange and negation are respectively
$$
 A=\frac D4\left(1+\frac{2^{\omega(m)}}{\varphi(m)}\right),\qquad
 B=D-A,\qquad C=D/4 .
$$
The invariant dimension counts orbits, since vectors must be constant on each orbit. At odd prime $p$ this specializes to
$$
 A=\frac{(p-1)(p-2)(p+1)}4,\quad B=\frac{(p-1)(p-2)(3p-5)}4,\quad
 C=\frac{(p-1)^2(p-2)}4,\quad A-C=3C-B=\binom{p-1}2 .
$$
At two there are no frames. For primes $2,3,5,7,11,13,17,19$ this gives

| quantity | 2 | 3 | 5 | 7 | 11 | 13 | 17 | 19 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $A$ |0|2|18|60|270|462|1080|1530|
| $B$ |0|2|30|120|630|1122|2760|3978|
| $C$ |0|1|12|45|225|396|960|1377|

The final supplied $1137$ does not agree with this rule. The formulas make a prediction at 19, rather than establishing the intended continuation from the prefix alone. These are dimensions on formal coefficient frames, not counts of nonisomorphic tournaments.

## Where the extra dimension lives

Use equal unit answers $z$ in the original frame. Cramer's numerator for $H$ gives
$$
               H=\frac{z(t-1)}{t(r-s)},\qquad
               \gcd(H,m)=\gcd(t-1,m).
$$
For opposite answers the gcd is $\gcd(t+1,m)$. Thus the inversion-fixed frames have exactly the property that **each prime power of $m$ forces one of the two signed first coordinates to vanish**. At such a frame $t$ chooses a unitary divisor $d\parallel m$ by taking sign $+1$ on $d$ and $-1$ on $m/d$. Its radical records the chosen squarefree support. The complementary divisor is recorded by the opposite answer.

Removing the inversion-fixed condition fills the whole divisor box. Every $d\mid m$ occurs as $\gcd(t-1,m)$ with $t$ a unit. At $\ell^a\parallel m$ the local number of scales for $j=\nu_\ell(d)$ equals
$$
 \begin{cases}
 (\ell-2)\ell^{a-1}& j=0,\\
 (\ell-1)\ell^{a-j-1}& 0<j<a,\\
 1& j=a .
 \end{cases}
$$
This follows by counting units at exact distance $\ell^{-j}$ from 1 in the $\ell$-adic metric. The product counts scale choices, whereas the following statement counts **distinct divisor labels**.

Keep $1<d<m$. The number of nonsquarefree labels equals the number of prime labels exactly for $m=p,p^3,p^2qr$ with distinct prime letters in the last case, by [DB1 of the divisor-balance classification](../05-knowledge/results/arithmetic_braids_20260917_divisors.md#db1-the-users-divisor-equality-has-exactly-the-three-claimed-shapes). This translates the prior classification into a test on the first Cramer coordinate. At $p^3$ the two labels $p,p^2$ have unequal weights $p(p-1)$ and $p-1$. This is why those shapes describe a label balance but do not introduce another factor into the primitive sieve.

**Scope.** The frame counts and Cramer tests concern residues. The linear map on the two coordinates need not preserve real heights or tournament realizability under row inversion. Even the nonsingular joint density does not put positive mass on a specified exact integer.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_two_intact_readings.py`. The [checker](../04-computation/experiments/chan_pak_two_intact_readings.py) counts the two kinds of orbits at the listed odd primes and three composites. It compares every normalized right-hand side with direct primitive residue enumeration at several moduli and tests the weighted divisor distribution through 501.


## A lower bound at zero itself by reciprocal factors

**PROVED.** The sieve forgets multiplicity inside an exact profile. We can force a growing multiplicity on a family of such profiles. With a single given right port $(b,v)$ put $e=bH+2vK-N$. There are explicit pairs $(H_d,K_d)$ for which the fiber **at $e=0$**, for $N=bH_d+2vK_d$, contains at least $2^d$ nonisomorphic strong left blocks of order $4^d$, $d\ge2$. For right order $<4^d-2$ the joined tournaments themselves are pairwise nonisomorphic.

Here is the construction. Write $X_w(z)=\sum_{i<n}w_i z^i$ for an endpoint word, and put
$$
 C_w(z)=(1-z)X_w(z)+z^n,\qquad C^*(z)=z^n C(z^{-1}).
$$
These are precisely the polynomials of degree $n$ whose nonzero coefficients alternate $+1,-1,\ldots,+1$, starting at zero. Indeed the partial sums before the final exponent recover the bits. If $\tilde w$ is reverse complement then $C_w^*=C_{\tilde w}$. Hence
$$
 C_w C_w^*=(1-z)^2 X_w X_{\tilde w}\pmod {z^n}.
$$
The coefficient of $z^{n-1-j}$ in $X_w X_{\tilde w}$ counts the pairs $w_i=1,w_{i+j}=0$. The product $C_w C_w^*$ therefore determines all positive-distance inversion counts, and by [the one-apex slot formula (2)](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places) the entire cover polynomial. The converse for the inversion counts also holds. Their equality determines the product below degree $n-1$, the coefficient of $z^{n-1}$ of $X_w X_{\tilde w}$ always vanishes, and symmetry and evaluation at one recover the remaining coefficients.

Take $L=1-z+z^3$ or $L^*=1-z^2+z^3$ independently in
$$
                   C(z)=\prod_{j=0}^{d-1} L_j(z^{4^j}).
$$
Base-four position sets do not overlap. At each new digit the three successive blocks are a copy, its negative, and a copy again, so the alternating condition persists. The degree is $4^d-1$, and the support recovers every digit choice. Each reciprocal flip preserves $CC^*$, proving exact equality of all readings, with no averaging over the target. Take $H_d,K_d$ from the word with all choices $L$.

For $d\ge2$ there are at least two disjoint pairs of chain indices with tags $1,0$ in increasing order: use the first and last copies of the lowest digit with higher digits all zero or all three. Thus two triangles meet only at the apex, making it the unique vertex whose deletion leaves a transitive tournament. The remaining transitive order recovers the word. The joined board retains the left block as a homogeneous strong subtournament. Two overlapping, nonnested homogeneous sets cannot both be strong: one external arrow between their differences orders the two differences and their intersection transitively as three blocks. Thus a strong homogeneous block larger than half the board is unique at its size. This proves the host assertion.

**FINITE-EXACT prime and sevenfold hits.** At $d=3$ the pair is
$$
 (H_3,K_3)=(4712617332880698965,\ 962098495717398720622034218544).
$$
These coordinates are coprime, so all eight blocks have $G=1$. The rooted one-apex right ports $(9,11)$ and $(63,77)$ give respectively
$$
      p=21166166905825185409680679098653,\qquad 7p .
$$
The second right port has common factor seven. Here multiplicity is in the intact left blocks, not in distinct right coordinates. The [ordinal transfer](chan-pak-exact-multiplicity.md) gives primitive pairs in both lanes by a different mechanism. The same checker computes both ports, the eight identical profiles and a Lucas primality certificate by exact integer arithmetic. This gives eight nonisomorphic joined tournaments **for each** of these two prescribed integers. It does not show that arbitrary $p,7p$ admit an initial exact hit, nor that the repeated profiles are always primitive. Already $\gcd(H_2,K_2)=5$.

