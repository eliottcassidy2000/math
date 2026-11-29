# The two local quintics at 11 and the five-term Pollock packet

**PROVED:** local 5-primary growth, a Fermat-field obstruction, and the
one-broken-slot congruence theorem. **FINITE-EXACT:** the orbit sums and
replay controls. **OPEN:** positive integer Pollock coverage.

Inheritance: the [25-point tournament session](../elliptic_point_tournaments_4_10_11_20261129/README.md)
identified the Galois action but not the local source of the growth.
[Fermat-prime moment lifts](../fermat_fields_moore_gram_and_pollock_lifts_20261126/README.md)
separate regular roots from rank loss.
[The Pollock common-contact stencil](../pollock_five_clebsch_and_defect_20261126/README.md)
already proves that two tetrahedral numbers cover all congruence classes.
The new question is whether local freedom survives locking the same five
summand indices to a prescribed orbit pattern.

## 1. The same group of 25 hides two local mechanisms

Let $E=X_1(11):y^2+y=x^3-x^2$ and $K=\mathbb Q(\zeta_{11})^+$.
[Najman's calculation](https://web.math.pmf.unizg.hr/~fnajman/prime_degree.pdf)
gives $E(K)=C_{25}$, of rank zero. Its five rational points form $C_5$.
Compare $L=K_{11}$, a totally ramified quintic, to the unramified
quintic $U/\mathbb Q_{11}$.

[Tate uniformization](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf)
identifies the local points with the multiplicative group modulo
$q^\mathbb Z$, over the base field or finite extensions.
Here $\Delta=-11,c_4=16,c_6=-152$. The discriminant has valuation one
and $c_4$ is a unit, so reduction is multiplicative; it is split
since $-c_6\equiv9\bmod11$. By $j=q^{-1}+744+O(q)$,
$v_{11}(q)=1$ and $q/11\equiv-1/16^3\equiv8\bmod11$.
Let $\eta\in\mu_5$ reduce to $3$; then $q/(11\eta)\equiv-1\bmod11$,
a fifth power in $\mathbb Q_{11}$ by Hensel. But $8$ itself is not
a fifth power in $\mathbb F_{11}^{\times}$.

Write $\lambda=2-\zeta_{11}-\zeta_{11}^{-1}$. Its polynomial is
$$
\lambda^5-11\lambda^4+44\lambda^3-77\lambda^2+55\lambda-11=0.
$$
It follows by substituting $t=2-\lambda$ into the real cyclotomic
polynomial $t^5+t^4-4t^3-3t^2+3t+1$. Since the displayed polynomial
is Eisenstein at 11, $\lambda$ is a uniformizer. It yields
$\lambda^5/11\equiv1\bmod\lambda$, so dividing $\lambda$ by a Hensel
fifth root of that principal unit gives a fifth root of 11 in $L$.

Consequently $L$ contains $u$ with $u^5=q/\eta$; its Tate class has
order 25 and $5[u]=[\eta^{-1}]$. But $q^{1/5}$ itself is **not** in $L$:
dividing it by $11^{1/5}$ would give a unit with fifth power 8 in the
residue field. The cyclic growth comes from a **twisted** period root.

The valuation of a representative is well-defined modulo $e=v(q)$,
with normalized valuation in a field of ramification degree $e$.
The kernel on 5-primary torsion is exactly the 5-power roots of unity:
a unit whose $5^n$th power equals a power of $q$ must have that power
equal to 1. Thus:

| Field over $\mathbb Q_{11}$ | 5-primary group | Source of new order 25 |
|---|---|---|
| Base | $C_5$ | none |
| Ramified quintic $L$ | $C_{25}$ | twisted period root, projects onto valuation classes mod 5 |
| Unramified quintic $U$ | $C_{25}$ | $\mu_{25}$ in residue degree 5, valuation zero |
| Compositum $LU$ | $C_{25}\times C_5$ | both mechanisms |

Indeed $v_5(11^5-1)=2$, so the unit kernel in $U$ and $LU$ has order
25. In the compositum, the ramified generator maps onto the valuation
image $C_5$. Together with the unit subgroup it generates the order-125
group, of exponent 25. These are local points, not a global point count.

**All local quintics.** The five totally ramified quintics are
$L_c=\mathbb Q_{11}((11\eta^c)^{1/5})$ for $c\in\mathbb F_5$, with
$L=L_0$. To see completeness, in any totally ramified quintic the fifth
power of a uniformizer divided by 11 is a unit. Choose a base unit with
the same residue and remove the principal-unit factor by Hensel.
The unit fifth-power classes in the base are represented by $\eta^c$.
The five fields are distinct because their Kummer lines, each with
valuation coordinate normalized to 1, are distinct. Multiplying the
displayed fifth root by a base-field unit gives a representative with
fifth power exactly $q\eta^{c-1}$. Its Tate class projects to 1 in
the valuation quotient, and multiplication by 5 gives $\eta^{c-1}$.
Thus **$c=1$ gives $C_5^2$**, the case of the untwisted period root;
the other four ramified quintics give $C_{25}$. Including $U$, there
are five cyclic and one split **25-point** local torsion groups.

**Fermat fields.** In fact no point of order 25 on $E$ is defined
over *any* number field of degree prime to 5. At least one local
degree over 11 is prime to 5, since the local degrees sum to the
global degree. Both its ramification and residue degrees are then
prime to 5. The valuation quotient cannot see 5-primary torsion, and
the unit subgroup has no $\mu_{25}$: 11 has order 5 mod 25.
This applies to all constructible polygon fields and their composita,
not merely the known five Fermat primes. If $P$ is a Fermat prime,
$K$ is also linearly disjoint from its maximal real cyclotomic field
by coprime degrees; adjoining the latter cannot shorten the size-five
orbits in the known global $C_{25}$.

The [attached Mumford-curve paper](https://arxiv.org/abs/2607.02160)
suggests inspecting the period lattice instead of just the count;
we only need its genus-one antecedent here. The
[attached Jaswal preprint](https://manvirjaswal.github.io/papers/z2z4-rank-6/)
uses a reduction matrix mod 3 to detect six independent non-torsion
directions while controlling $C_2\times C_4$ torsion. That is a different
growth mechanism: rank via base change and specialization, rather
than a changed period or roots of unity.

## 2. The Galois orbit imposes a five-term Pollock constraint

Mark a generator of $E(K)=C_{25}$ and label its multiples by
$n\bmod25$. The Galois action is $n\mapsto (1+5j)n$, so the four
nonfixed orbits are $a+5\mathbb Z/25$ for $a=1,2,3,4$. Their
elliptic trace is $[5]$, as the sum of the five multipliers is
$55\equiv5\bmod25$. An order-five action on $C_5^2$ instead has zero
trace operator: write it $I+N$, with $N^2=0$, and sum $I+jN$ over
$j$. Equal group orders thus need not give the same orbit sum.

Use $T(n)=n(n+1)(n+2)/6$ for $n\ge0$. Call a five-term sum
**intact** if its indices represent the five classes in one nonfixed
orbit. The labels are an explicit choice, not intrinsic heights of
elliptic points. For the canonical representatives,
$$
\sum_{j=0}^4 T(a+5j)=\frac{5}{6}\bigl((a+11)^3+149(a+11)\bigr).
$$
The centered offsets are $0,\pm5,\pm10$, with square sum 250 and
vanishing odd moments. The four sums are 2930, 3445, 4025 and 4675;
modulo 25 these are 5, 20, 0 and 0 (modulo 125: 55, 70, 25, 50).

For arbitrary representatives the sum is $5T(a)\bmod25$:
the linear term in $5j$ sums to zero modulo 25. Thus an intact
packet never represents a prime as an actual sum of positive terms:
it is divisible by 5 and exceeds 5. In contrast, the
[exact two-summand result](https://vadim.sdsu.edu/maa-tetrahedral-v3.pdf)
has **5 and 11 as its only odd primes**, namely $1+4$ and $1+10$.
These are the first Fermat prime greater than 3 and the conductor,
respectively. This is a separate integer theorem, not a consequence
of the Tate argument.

## 3. One broken slot is sufficient and uniformly necessary

**Theorem.** For every modulus $M\ge1$, a residue $R$ has an intact
representation if and only if its restriction to $\gcd(M,25)$ is the
restriction of one of $0,5,20\bmod25$. For every $M,R$, a representation
exists with **four** classes $a,a+5,a+10,a+15\bmod25$ from one nonfixed
orbit and a fifth index outside that orbit. All five can be chosen
distinct, positive and at most $6\,\operatorname{lcm}(M,25)$.
This proves the sharp cost of breaking the marking for congruences,
not a size bound suitable for the positive integer conjecture.

**At 5.** The derivative $T'=(3(n+1)^2-1)/6$ is nowhere zero mod 5
since 3 is nonsquare. For an intact packet, lift the sum from mod 25
by varying just one index within its prescribed class. For a broken
packet the residue is $T(b)-T(a)\bmod5$. The image is $\{0,1,-1\}$,
all attained with $a\ne0$, and its differences cover all five
residues. We can always take $b\ne a$ (for difference zero, take
$a=3,b=4$). Hold the four index classes fixed and Hensel-lift the fifth.

**Other primes.** Use the inherited two-summand congruence theorem
on two of the four retained indices, taking the other three as zero
locally. For 2 and 3 one extra input digit suffices. CRT combines
the marked constraints on each index, with period dividing
$6\,\operatorname{lcm}(M,25)$. Distinctness follows from the
different mod-25 classes. These are the same five marked slots at
every prime, not a different five-term template at each prime.

At every Fermat prime $p>3$, $p\equiv5\bmod12$, so again no derivative
vanishes. Of the possible outputs of $T\bmod p$, $(p-1)/2$ have
one preimage and $(p+1)/6$ have three; the rest have zero.
In the inherited collision calculation, center the input at $n+1$;
the conic $x^2+xy+y^2=1$ is a nonsplit norm-one torus of order $p+1$.
Every point represents an ordered collision, without a diagonal
contribution, and each three-root fiber gives six collisions.
Thus the **dyadic** chord field is controlled by $p-1$, whereas
the **threefold** Pollock ambiguity is controlled by $p+1$.
At 11 the image has four one-root, two two-root and one three-root
fiber; both critical fibers have a regular alternate.

The next integer target is stringent: control the representatives
within windows of size comparable to $R^{1/3}$ and fix the quotient
after division by $M$, not just the residue. The one-break theorem
does not furnish that control.

## Replay

Run python3 replay.py for the four sums, residue fiber counts, 100
mixed-modulus broken-packet lifts and 12 intact lifts.
