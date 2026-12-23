# When sevenfold multiplication and the one-arc switch agree

**PROVED.** On the same binary word $U$ take the two actual pairs of ordinary tournament Hamilton counts
$$(P,7P),\qquad(B,B+2)$$
from the [paired septuples](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md) and the [protected bridge](../05-knowledge/results/chanpak_modular_complete_protected_bridge_20261202/README.md). They agree coordinatewise modulo $N\ge1$ for some positive $U$ exactly when
$$3\nmid N\quad\text{and}\quad16\nmid N.$$
In every allowed case they agree at every sufficiently large bit length $\ge C\log(2N)$. If $U$ must be odd, replace $16\nmid N$ by $4\nmid N$. Agreement as integers is impossible.

This gives an all-moduli test of a proposed merge of the two constructions. Chan–Pak asks for witnesses of $p$ and $7p$. It does not require their simultaneous realization as a pair of neighboring counts.

## Why 16 is the first binary obstruction

Use the marked [logarithmic-width theorem](chan-pak-neighboring-fibers.md) on the word $U$, so that $(U,u)$ can be prescribed arbitrarily modulo $2N$ at those widths. Here $u=-F(U)$ in that note, while $f$ below denotes the weighted inversion sum of the [carry sieve](chan-pak-carry-sieve.md). These differ. In fact, with $e=U\bmod2$,
$$f(U)=U-e+2u.$$
This follows by induction, since $u(2v+i)=u(v)-i\lceil v/2\rceil$ and $f(2v+i)=f(v)+(1-i)(v+(v\bmod2))$. The two lower counts become
$$P=37-10e+38U+22u,\qquad B=37+94U+46u.$$

Agreement forces $P=B$ and $3P=1$ at odd moduli, excluding 3. Conversely the following rational solutions give $P=B=1/3$ and so $7P=B+2$.

| chosen parity $e$ | $U$ | $u$ |
|---|---:|---:|
| 0 | $11/4$ | $-77/12$ |
| 1 | $21/16$ | $-167/48$ |

Read these as residues at the odd part of $N$ coprime to three. Parity is prescribed separately. At $2^a$, agreement implies
$$12P=4\pmod{2^a},\qquad 23P-11B=444-230e-160U.$$
For $e=0$ the right-hand side is $12\bmod16$, for $e=1$ it is $2\bmod4$. These give the necessary bounds. For even $U$ choose $(U,u)=(0,1)\bmod8$, giving $P=B=3\bmod8$. For odd $U$ both counts are odd. CRT and the marked theorem prove sufficiency. The equality $6P=2$ fails as an integer.

## The unique odd prime at 8, 9 and 10

The common residue pair must be $(1/3,7/3)$ at odd allowed moduli. Asking for the interval of length two centered on $9=3^2$, starting at $8=2^3$, picks out 23 by three equal defects,
$$7\cdot8-(8+2)=7^2-3=2(3\cdot8-1)=46.$$
Thus **23 is the only odd prime** where multiplying 8 by seven moves it to 10, and also the only one where two sevenfold moves act as tripling. At 23 we have
$$7=-2^4,\quad 7^2=3,\quad 7^3=21,\quad 7^4=9,\quad 7^{11}=-1.$$
The excluded counts 7 and 21 are consecutive odd powers in this residue cycle. The actual **attained** counts $49,343$ reduce to 3 and 21. This alone illustrates the loss in passing to residues.

For an odd common address the required pair $(U,f(U))\bmod23$ is uniquely $(20,13)$ since the two forms have determinant $-160$. In the [Paley tournament](chan-pak-23-bridges.md), multiplication by seven reverses all arrows, its square preserves them, and $7^{13}t-1=-(3t+1)$ gives the explicit two-completion tie at 17. Multiplication by 8 and 9 preserves every arrow. The midpoint 9 is also the one exit in the [23-site square-sum graph](chan-pak-23-squares-and-three-children.md) that is an endpoint of the unique 15-site path. The equality $8+8=16$ does not create an edge because consecutive labels in a path must be distinct. The graph construction uses the actual square-sum test. No Paley adjacency is inferred from it.

## Simultaneous agreement to a growing power of 23

**PROVED.** For every fixed $0<\epsilon<1/10$ there is $\gamma>0$ such that, for every sufficiently large real $X$, on either specified side within $X^{1/2+\epsilon}$ one can realize $P$ with all the following properties on a single word.

* $7P$ occurs exactly, and $B,B+2$ are a literal one-arc pair.
* The two pairs agree modulo $23^j$ for $j=\lceil\gamma\log_{23}X\rceil$.
* Every prime factor of $P B(B+2)$ exceeds $X^\gamma$.

Indeed take the odd-address blocks of [the carry sieve, section 3](chan-pak-carry-sieve.md), with $2^n\asymp X^{2\epsilon}$. Replace the condition modulo 23 by the odd row of the table modulo $M=23^j$, translating to $(U,f(U))$ by $f(U)=U-1+2u$. It gives three units. Keep the conditions on the other small primes. For some fixed $\delta,c>0$ that proof gives per-class probability error $O(2^{-cn})$ for every odd modulus at most $2^{\delta n}$. The restricted mass is $\asymp M^{-2}$ if $M$ is small enough. At squarefree sieve modulus $d\le R$ coprime to the preassigned primes, the conditional error is $O(M^2d^2 2^{-cn})$, by summing at most $d^2$ CRT classes and dividing by this mass. Choose $R=2^{\alpha n}$, $0<\alpha<\min(\delta/3,c/6)$. Take $\gamma$ small enough that $M\le R$ and $X^\gamma\le R^{1/u_*}$, with $u_*$ the fixed sieve parameter. Then $M^2R^3 2^{-cn}$ is exponentially small and the sieve still gives a positive count. This proves simultaneous power-size agreement and roughness. Even this precision coexists with the real slope $B/P\to71/27$.

## One cubic explains a second 23 and its failure to lift

Put $g(t)=t^3-t-1$, the characteristic polynomial of the Padovan recurrence. Its discriminant is $4-27=-23$. Here
$$g(3)=23,\quad g(10)=23\cdot43,\qquad g(t)\equiv(t-3)(t-10)^2\bmod23.$$
The simple root is the tripling multiplier, the double root is the upper endpoint of the matching pair. The factor 43 is also the middle root $43^2=553+144\cdot9$ of the square-sum common exit. Only the cubic factorization enters the next argument.

The double root has **no lift even modulo $23^2$** since $23\mid g'(10)$ and $23^2\nmid g(10)$. Indeed the forced matching value $7/3$ gives $g(7/3)=11\cdot23/27$. In contrast the Hamilton congruences lift to every $23^j$. This separates the cubic analogy sharply from the proof of the sieve.

There is a literal three-dimensional clock as well. The Padovan companion matrix over $\mathbb F_{23}$ has minimal polynomial $g$. The scalar 3 has order 11 and 10 has order 22, as $10=7/3=7^{-1}$ and 7 has order 22. The repeated root gives a nontrivial size-two Jordan block, whose unipotent part has order 23. Hence the matrix has order $22\cdot23=506$. Keeping only the three eigenvalues would give period 22. This is the linear recurrence version of losing a marked direction.

## A prime example with different global arithmetic on the same word

**FINITE-EXACT.** For $U=3940495$ and $f(U)=230634$ the formulas give

| witness | count | residue mod 23 |
|---|---:|---:|
| $P$ | 108930377 | 8 |
| $7P$ | 762512639 | 10 |
| $B$ | 285079787 | 8 |
| $B+2$ | 285079789 | 10 |

Here $P,B,B+2$ are all prime. The two primes in residue 8 differ on the global test of the [two Farey classes of discriminant −23](first-25-farey-discriminant-23-local-global-class-bit.md). In fact
$$P=6243^2+23\cdot1744^2,\qquad B=2x^2+xy+3y^2,\quad(x,y)=(-2336,9957).$$
No $a^2+23b^2=B$ is possible by checking $0\le b\le\sqrt{B/23}$. For odd primes this diagonal representation is equivalent to one by $X^2+XY+6Y^2$ since odd values force $Y$ even.

**CITED.** By [the Wilton congruences, equation (3.4), and the cubic and Padovan tests immediately after them](https://pure.mpg.de/pubman/item/item_3610649_4/component/file_3610650/2409.03428.pdf#page=7), the following table results. The sequence $D_0=0,D_1=D_2=1$ has $D_i=D_{i-2}+D_{i-3}$. For these primes $\tau(p)$ is Ramanujan's coefficient of $q^p$ in $q\prod_{i\ge1}(1-q^i)^{24}$. Its residue agrees with the coefficient in $q\prod(1-q^i)(1-q^{23i})$ by Frobenius.

| $p$ | $\tau(p)\bmod23$ | distinct roots of $g\bmod p$ | $p\mid D_{p-1}$ |
|---|---:|---:|---|
| $P$ | 2 | 3 | yes |
| $B$ | $-1$ | 0 | no |
| $B+2$ | 0 | 1 | no |

Thus even a common input, two actual prime witnesses, and an identical residue at 23 leave the split between a full triple and an irreducible cubic undecided. The additional information here is a representation by the principal form, also detectable from one specified term of the recurrence.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_23_match.py`. The [integer replay](../04-computation/experiments/chan_pak_23_match.py) checks the two registers, the modular classification through 128 on marked residues, the companion order and the example by trial division, bounded form search, recurrence powering and cubic polynomial arithmetic. It does not expand the modular form to hundreds of millions of terms.
