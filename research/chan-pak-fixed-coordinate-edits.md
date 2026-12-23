# Primitive ports in narrow boxes with a prescribed linear reading

## Two strings of edits that keep the second coordinate fixed

**PROVED with finite letters.** In the [ordinal port construction](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word), write $(g,f,P,Q,S,T,E)$ in the order used there. We give choices that keep $u$ fixed while making coincidences of $h$ modulo large primes exponentially rare in the length of the edit string. Keep the old neutral copies unchanged.

Take the four-vertex ordinary tournament $C$ with zero-based outgoing row masks $(2,12,9,1)$. Subscripts on a letter indicate the mask of vertices beaten by the apex. The ordinal sums
$$
   I=1_0 C_2 1_0,\qquad J=1_0 1_1 C_0
$$
have profiles
$$
  (5,128,14,113,0,5,0),\qquad(5,128,32,113,0,5,0).
$$
These follow from the subset count in the accompanying checker. Place two strings of $r$ letters from $\{I,J\}$, separated by one $1_1$. In each string independently choose uniformly among words containing exactly $\lfloor r/2\rfloor$ copies of $J$. Keep all exterior letters fixed. Denote the product of all ordinary counts by $g_*$.

For every prime $p>\max(113,2\cdot128^r)$ not dividing $g_*$ and every residue $a_0$,
$$
 \Pr(h\equiv a_0\bmod p)\ \le\ {r\choose\lfloor r/2\rfloor}^{-1}
       \le (r+1)2^{-r}.
$$
The full $u$ is constant. No randomness outside the two strings is assumed.

Indeed, for a word $B$ put $q_B=Q_B/g_B$. This is zero for the empty word. Prepending either $I$ or $J$ sends $q$ to $(113+128q)/5$ with fixed point $c=-113/123$. Prepending $1_1$ sends $q$ to $2q$. These rules and $u=g_*+Q_{\rm whole}$ prove constancy. The change from $I$ to $J$ just before a tail $B$ gives
$$
       \frac{\Delta h}{g_*}=\frac{18}{5}(1+q_B).
$$
In fact $h_I$ and $h_J$ differ by 18, as do $P_I,P_J$. The unchanged $Q,S,T,g,f$ remove all other differences in the ordinal formula for $h$. In particular the multiplier from the word before the edited site is exactly its ordinary count.

For the string immediately preceding $B$, the coefficient at distance $j=0,\ldots,r-1$ from its right end is
$$
  \frac{18}{5}\left(1+c+(128/5)^j(q_B-c)\right).
$$
The constant part cancels in a comparison of two words of equal weight. When $q_B\ne c\bmod p$ the readings are distinct modulo $p$. Otherwise the difference of two distinct choices would give
$$
           \sum_{j=0}^{r-1} e_j 128^j5^{r-1-j}\equiv0\pmod p,
         \qquad e_j\in\{-1,0,1\},\quad e\ne0.
$$
The largest nonzero term dominates all smaller ones, and the absolute value is less than $2\cdot128^r$. At least one string is injective. If the tail after the second has $q=c$ modulo $p$, traversing that string preserves $c$ and the separating singleton changes it to $2c\ne c$. Which string works is independent of both choices. Fix the other string to get the probability bound.

## A single varying port, with a power-sized modulus

**PROVED using the paired-sieve digit estimate.** Fix $0<\delta<1$ and a finite set $S'$ of odd primes containing
$$
 \mathcal P=\{5,13,19,23\},\quad\mathcal F=\{17,37,61\},\quad
 \{3,7,11,79,131,239\}.
$$
Let $a,b$ be coprime positive integers with $a$ odd, $b$ even, all odd prime factors in $S'$, and $a+b$ a unit at every prime in $\mathcal P$. There are constants $\eta,\lambda,\xi>0$ with the following property for all large $X$. Take $X^\delta\le W\le U\le X$, any $1\le m\le X^\lambda$ coprime to $2\prod_{p\in S'}p$, and any unit $d\bmod m$. There are at least
$$
                     W^{1.258+\xi}/m
$$
distinct primitive strong ports $(h,u)$ on $O(\log X)$ vertices satisfying
$$
 U\le u\le U+W,\qquad 0.8\le h/u\le0.9,\qquad
 ah+bu\equiv d\pmod m.
$$
Both $h$ and $ah+bu$ have no prime factor through $X^\eta$. Also $u$ is a unit at $S'$ and $K=P(2)$ is a unit at every prime of $S'\setminus(\{3\}\cup\mathcal F)$. In particular $G=1$ since any prime factor of the content divides $h$ and is bounded by the tournament order.

**Placement and entropy.** Use the [fixed-modulus box construction](chan-pak-realization-at-a-prescribed-answer.md#the-finite-tests-and-the-real-box) with only $S'$ and 2 as fixed places. Reserve $u=1$ at all of $S'$. At $\mathcal P$ take $h=1$, as required by the guards. At each remaining place of $S'$ choose a nonzero $h$ avoiding $ah+b=0$ there, possible by coprimality. The additional modulus $m$ is tested on the free suffix only. Use $k$ equal-composition blocks of the original alphabet, with $B_*$ choices per block and two-slot multiplier $M_0$. Retain the $\lceil k/\sqrt{\log(k+2)}\rceil$ original neutral copies with a fixed choice throughout. Insert the two edit strings immediately after them and before the last fully contacted guards, with $r=\lceil\tau\log_2 X\rceil$. The guard congruences are unchanged since the new products have prime factors only 2 and 5.

As in [the paired construction, §§2–3](chan-pak-paired-central-sieve.md#2-two-large-libraries-with-a-long-free-suffix), use $l=\lfloor\epsilon_0 k\rfloor$ free suffix bits for a small fixed $\epsilon_0>0$, taking $k$ maximal with $F2^l\le W/8$, where $F$ is the pre-suffix two-slot product. Use the same aligned $2^l$-term interval for the suffix integer for all choices. The cost of the new letters in $\log F$ is $14\tau\log X+O(1)$. Thus
$$
 k(\log M_0+\epsilon_0\log 2)=\log W-14\tau\log X+o(\log X).
$$
For sufficiently small $\epsilon_0$ and $0<\tau\le\tau_0(\delta)$ we have $l\gg_\delta\log X$ uniformly in $\tau$, and
$$
                L=B_*^k2^l\ge W^{1.258+2\xi}
$$
for some $\xi>0$, by $\log B_*/\log M_0>1.258$. This count excludes the choices of edits. Strength and the slope and scale estimates still hold. For fixed edit strings the decoder still separates all $L$ ports. Indeed the suffix integer is recovered from $u$, and after any first difference among the free blocks the neutral copies still ensure an exponentially small slope error in their length. The added letters only decrease the product of ordinary to two-slot ratios. The total number of letters stays $O(k)$.

**Joint residues.** For fixed middle word and edits let $\Lambda>0$ be the model density of the fixed tests. For any odd $q\le X^\gamma$ coprime to the fixed places, every prescribed pair $(h,u)$ modulo $q$ has probability together with the fixed tests
$$
                         \Lambda/q^2+O(X^{-\kappa})
$$
over the suffix. The positive exponents $\gamma,\kappa$ may be chosen uniformly for $\tau\le\tau_0$. Here are the details for extending [the paired digit estimate](chan-pak-paired-central-sieve.md#3-uniform-local-tests-before-deleting-vertices). The first quadratic row off $\mathcal P$ has unit multiplier, the second row at the tested primes has multiplier $F$, also a unit. At $\mathcal P$ the first row is determined by the linear suffix integer. The second row there alone has a nonzero mixed difference. With the normalized slot weights, compare distance one to distance $t-1$ for a common period $t$ divisible by $p-1$. The difference is $1/2-10/9=-11/18$, nonzero for $p\in\mathcal P$. Elsewhere when both rows are tested their independence at primes $\ge5$ is the [fixed-prime calculation](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places). Hence the bounded-frequency mixed switches apply unchanged, including at five. All linear suffix tests have unit multiplier except at $\mathcal F$, where the requested $u$ is already imposed by the initial guards. The extra second-row phases are periodic away from distance one with fixed periods. For a growing first-row conductor $a_0$ the same shift filter using a common period $t$ leaves a jump of order at least $a_0/\gcd(a_0,3(2^t-1))$. This argument uses the additive order, so $q$ need not be squarefree. Pure linear frequencies cost $O_{S'}(q/2^l)$. Fourier inversion gives the assertion, decreasing $\gamma$ if necessary. All fixed tests have positive model mass independently of the permitted residues.

**Sieve.** Take $\rho>0$ small and $\lambda\le\rho$ with $2\rho<\gamma$, $7\rho<\kappa$. For squarefree $s\le X^\rho$ supported away from $2m\prod_{p\in S'}p$, impose the fixed tests, the target residue and $s\mid h(ah+bu)$. The resulting probability is
$$
 \frac{\Lambda}{m}\prod_{p\mid s}(2/p-1/p^2)
                   +O((ms)^2X^{-\kappa}).
$$
Indeed $b$ is invertible at all these varying places. There are exactly $m$ residue pairs at $m$ and two distinct zero lines at each prime of $s$. At primes dividing $m$ one must also exclude $p\mid h$ since the target test only forces $p\nmid ah+bu$. For clarity, impose $h$ a unit modulo $m$ from the outset, changing $\Lambda/m$ above to $\Lambda\varphi(m)/m^2$ with the same error bound. The sum of errors is $O(m^2 X^{3\rho-\kappa})$. The [fundamental lemma, conditions C1 and C2](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf) applies in dimension two by domination by the full product of $(1-1/p)^{-2}$. Take $\eta>0$ sufficiently small compared to $\rho$, and decrease $\lambda$ so $\lambda<\eta$. The surviving fraction is
$$
 \gg \frac{\varphi(m)}{m^2}
   \prod_{\substack{p\le X^\eta\\p\nmid 2m,\ p\notin S'}}(1-1/p)^2
       \gg \frac1{\varphi(m)(\log X)^2}.
$$
Here the error is negligible by the choice of exponents. Both integers are odd and their small fixed primes have already been excluded.

**Primitivity.** Choose $0<\tau\le\tau_0$ with $7\tau<\eta$, then $0<\lambda<\tau$ small enough to meet all earlier requirements. Now $2\cdot128^r<X^\eta$ eventually. At fixed middle word and suffix, $u$ has at most $1/\eta$ distinct prime divisors above $X^\eta$, independent of the edits. The ordinary product $g_*$ has only fixed prime factors. By the two-string bound the unconditional fraction lost to common primes above $X^\eta$ is $X^{-\tau+o(1)}$, negligible relative to the preceding sieve lower bound. Smaller common primes are impossible. Average over the edits and then fix one pair of strings retaining at least that order of magnitude times $L$ words. The decoder and exponent margin give the asserted number of distinct ports.

The [finite checker](../04-computation/experiments/chan_pak_fixed_coordinate_edits.py) tests the two letters, equal-weight edits through length nine and an inactive second string. Run `python3 -B 04-computation/experiments/chan_pak_fixed_coordinate_edits.py` from the repository root.
