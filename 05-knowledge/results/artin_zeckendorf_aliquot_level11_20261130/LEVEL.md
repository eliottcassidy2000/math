# Primitive roots and the level-11 Hecke trace

**PROVED** for the splitting-field intersection and all finite prime-density statements below. **CONDITIONAL** for the three infinite primitive-root sieves under Hooley's GRH. Density means natural density relative to the primes. A finite set of bad primes has no effect.

The level-11 form is $f=\eta(z)^2\eta(11z)^2=\sum a_n q^n$. A model for its isogeny class is $E:y^2+y=x^3-x^2$, with rational 5-torsion. At a good prime put $h_p=\#E(\mathbf F_p)=p+1-a_p$. Here $h_p$ is the elliptic aliquot successor, and $s(n)=\sigma(n)-n$ is the ordinary aliquot sum. Background on the form and the existing project is in the [level-11 torsion notes](../schoenfeld_level11_torsion_flags_20261129/README.md) and the [elliptic curve database](https://www.lmfdb.org/EllipticCurve/Q/11/a/3).

## A single quadratic field controls the interaction

Let $L=\mathbf Q(E[2])$. For positive integers $r,s$ put
$$
 l=\operatorname{lcm}(r,s),\quad K_{r,s}=\mathbf Q(\zeta_l,2^{1/r},3^{1/s}),\quad D=\mathbf Q(\sqrt{-11}).
$$

**Theorem 1 (PROVED).** For all $r,s$,
$$
 L\cap K_{r,s}=
 \begin{cases}D&11\mid l,\\ \mathbf Q&11\nmid l.\end{cases}
$$
In particular this also holds for either one-base field by taking the other exponent equal to one.

*Proof.* Nonzero 2-torsion has $y=-1/2$. Its doubled $x$-coordinates are the roots of $X^3-2X^2+2$, Eisenstein at 2 with discriminant $-44$. Hence $L$ has group $S_3$ and sign field $D$. Set $N=\mathrm{Gal}(K_{r,s}/\mathbf Q(\zeta_l))$. The ratios by which an element of $N$ multiplies the two chosen radicals embed $N$ in $\mu_r\times\mu_s$. On this abelian normal subgroup, conjugation by a lift of $u\in(\mathbf Z/l)^\times$ acts as the scalar $u$.

If $K_{r,s}$ contained $L$, the image of $N$ in $S_3$ would be abelian and normal with abelian quotient. It must therefore be $A_3$. This forces $3\mid l$, and conjugation on $A_3$ would identify the sign character with the cyclotomic character modulo 3. Its field is $\mathbf Q(\sqrt{-3})$, contradicting the computed sign field. The intersection is Galois, so only $D$ or $\mathbf Q$ remains. For $11\mid l$, $D$ is the quadratic subfield of $\mathbf Q(\zeta_{11})$. For $11\nmid l$ the field $K_{r,s}$ is unramified at 11, as follows from the cyclotomic and radical polynomial discriminants. ∎

For odd $p\ne11$, $a_p$ is odd precisely when Frobenius on the three nonzero 2-torsion points is a 3-cycle. Indeed $p+1$ is even and a group of odd order has no involution. **Finite selection rule (PROVED).** Condition on any nonempty conjugacy-stable subset $C\subseteq\mathrm{Gal}(K_{r,s}/\mathbf Q)$. The proportion of odd traces is $1/3$ if $11\nmid l$. If $11\mid l$, it is $2\theta/3$, where $\theta$ is the fraction of $C$ fixing $D$. In particular complete splitting gives $2/3$ in the latter case. This follows by Chebotarev in the compositum, since over a fixed element of $C$ the $S_3$ component ranges over exactly the compatible sign coset, or over all of $S_3$ when the intersection is trivial. The two even-sign 3-cycles account for the factor two. See [Serre, Lectures on the distribution of points on varieties, §3.2](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf).

## Lifting the finite selection rule to primitive roots

Write
$$
 A=\prod_q\biggl(1-\frac1{q(q-1)}\biggr),\qquad
 B=\prod_q\biggl(1-\frac{2q-1}{q^2(q-1)}\biggr),
$$
where $q$ ranges over primes. For odd good $p$, $5\mid h_p$ by reduction of 5-torsion and $h_5=5$ directly at $p=5$. The parities of $h_p/5,h_p,a_p$ agree.

**Theorem 2 (CONDITIONAL).** Assume GRH for the Dedekind zeta functions of $K_{n,1}$ and $K_{1,n}$ for squarefree $n$. The table gives absolute prime densities. The last row also applies with 2 and 3 interchanged.

| Condition at $p$ | All such primes | Such primes with odd $h_p/5$ |
|---|---:|---:|
| One specified base among 2 and 3 is primitive | $A$ | $36A/109$ |
| Both 2 and 3 are primitive | $B$ | $1168B/3567$ |
| 3 is primitive and 2 is not | $A-B$ | $36A/109-1168B/3567$ |

*Degree calculation.* For squarefree $r,s$, $[K_{r,s}:\mathbf Q]=\varphi(l)rs$. Over $F=\mathbf Q(\zeta_l)$, for each prime $q\mid l$, the bases prescribed at $q$ are independent in $F^\times/F^{\times q}$. In detail, a nontrivial combination $c=2^i3^j$ with exponents reduced modulo $q$ has some prime valuation coprime to $q$. Consequently $[\mathbf Q(c^{1/q}):\mathbf Q]=q$, by ramification of this valuation. For odd $q$ this real field misses the nonreal conjugates, so it cannot be contained in the abelian extension $F/\mathbf Q$. Any $q$-th root in $F$ would put the positive root there as well. For $q=2$ the possibilities are $\sqrt 2,\sqrt3,\sqrt6$, all ramified at 2, while the squarefree conductor $l$ gives a cyclotomic field unramified at 2. This proves independence. Kummer theory gives degree $q^d$ for $d$ prescribed bases at $q$. These Galois extensions for distinct $q$ have coprime degrees, so their compositum has degree $rs$ over $F$. For squarefree exponents the prime-degree radicals generate the indicated radicals by Bézout.

*Finite sieve and limit.* At a prime away from the conductors, $q$ divides the residual index $(p-1)/\operatorname{ord}_p(g)$ exactly when $p$ splits completely in $\mathbf Q(\zeta_q,g^{1/q})$. Finite inclusion-exclusion and the degree formula give the local surviving fractions $1-u_q$, with $u_q=1/[q(q-1)]$ for one base and $u_q=(2q-1)/[q^2(q-1)]$ for both. In a signed inclusion-exclusion term, simultaneous splitting forces a trivial restriction to $D$ precisely when the term uses $q=11$. Thus after restricting to odd trace, the local factor at 11 changes from $1-u_{11}$ to $1-2u_{11}$, with a global factor $1/3$. All other factors persist. This gives the relative fractions
$$
 \frac{1-2/110}{3(1-1/110)}=\frac{36}{109},\qquad
 \frac{1-42/1210}{3(1-21/1210)}=\frac{1168}{3567}.
$$
Under [Hooley's theorem](https://doi.org/10.1515/crll.1967.225.209), the true one-base density is $A$ for each base. Its finite sieve is a superset with density tending to $A$, so their discrepancy has upper density tending to zero. For the joint sieve the discrepancy is bounded by the sum of the two single-base discrepancies. This transfers both the marked and unmarked finite sieve limits. In fact the two unmarked one-base density assertions suffice as hypotheses. Subtract the joint row from the one-base row for the asymmetric condition. ∎

At $p=7$, the orders of 2 and 3 are respectively 3 and 6. Here $(-11/7)=-1$, $a_7=-2$, and $h_7/5=2$. The first prime sharing the primitive-root behavior with the opposite trace parity is $p=31$. There the orders are 5 and 30, $a_{31}=7$, and $h_{31}/5=5$. The constructions distinguish two predicates at a prime, full multiplicative order and parity of an elliptic point count. The intersection theorem gives their exact common information at every finite sieve depth.

## Fibonacci weights select a second quadratic field

Let $F_0=0,F_1=1$ be the Fibonacci sequence used for the Zeckendorf place values. For odd $p\ne5$, put $\varepsilon_p=(5/p)$. Frobenius on the roots $\alpha,\beta$ of $X^2-X-1$ fixes both when $\varepsilon_p=1$ and exchanges them otherwise. Binet's formula gives $F_p\equiv\varepsilon_p\pmod p$ and $p\mid F_{p-\varepsilon_p}$. Thus the split sign selects a concrete index, $p-1$ or $p+1$, at which a place value is divisible by $p$. At $p=7$ the selected place value is $F_8=21$; at $p=31$ it is $F_{30}=832040$. The index need not be the first such index.

**Theorem 3 (CONDITIONAL for primitive roots; PROVED for each finite sieve).** Within the primes for which one specified base is primitive, the sign $\varepsilon_p=1$ has proportion $9/19$. Within the primes for which both bases are primitive, it has proportion $41/91$. In each of those two populations this Fibonacci sign and the parity of $h_p/5$ are independent in natural density, under the hypotheses of Theorem 2.

*Proof.* Insert the split condition in $D_5=\mathbf Q(\sqrt5)$ into a complete-splitting term of the finite sieve. If $5\mid l$, then $D_5\subset K_{r,s}$. Otherwise both $K_{r,s}$ and $L$ are unramified at 5, so $D_5$ is disjoint from their compositum. The factor in each term specifying $\varepsilon_p=1$ is therefore 1 or $1/2$, independently of its factor for odd trace. In the Euler product the Fibonacci condition changes only the factor at 5, and the odd-trace condition changes only the factor at 11. Once a finite sieve includes 5 and 11 the relative marker factors are already the limiting ones. For $u_5=1/20$ or $9/100$ respectively, the sign fraction is $(1/2-u_5)/(1-u_5)$, giving the two values above. Independence also holds for smaller finite sieves, with a factor $1/2$ for an omitted 5 or $1/3$ for an omitted 11. The same tail bound as in Theorem 2 passes these identities to primitive roots. ∎

The asymmetric prime-7 condition breaks that independence in a specific direction. Write $X=1_{\{\varepsilon_p=1\}}$, $Y=1_{\{h_p/5\text{ odd}\}}$, and set
$$
 (x_1,y_1)=(9/19,36/109),\qquad (x_2,y_2)=(41/91,1168/3567).
$$
For the primes where 3 is primitive and 2 fails, subtraction of the joint population from the one-base population gives
$$
 \operatorname{Cov}(X,Y)=-\frac{AB}{(A-B)^2}(x_1-x_2)(y_1-y_2)<0.
$$
Here covariance is computed with respect to relative prime density, under the same GRH. Both marginal differences are positive and $0<B<A$ follows from the Euler products. The Fibonacci divisor index and the elliptic successor parity therefore become negatively associated after excluding the second primitive root. A Zeckendorf expansion of an individual integer carries additional information beyond this single sign.

## Two marked packets in the tournament metagraph

The [signed metagraph bundle construction](../eta11_signed_metagraph_bundle_20261130/README.md) realizes a prescribed coefficient prefix as disjoint marked packets of black reflection-pairs over one pair of endpoint classes. Each marked pair contributes one sign. Consequently the parity of its packet cardinality equals the parity of $a_n$ at every tag, regardless of cancellation. At a prime tag its monomer rule gives exactly $|a_p|$ pairs of one sign.

**FINITE-EXACT.** Take a prefix ending at 353. The first prime tags of absolute coefficient 7 and 21 are respectively 31 and 353. They both have 3 primitive and 2 imprimitive.

| Prime tag | Order of 2 | Order of 3 | Signed coefficient | Marked pairs | $h_p/5$ |
|---:|---:|---:|---:|---:|---:|
| 31 | 5 | 30 | 7 | 7 | 5 |
| 353 | 88 | 352 | −21 | 21 | 75 |

This locates both forbidden unsigned Hamilton counts as packet cardinalities inside the same marked bundle. Passing from the underlying tournament to the selected packet is essential. The object counted here is a subset of its path-presentation reflection-pairs. The two forbidden counts therefore identify a concrete boundary for interpreting this construction as a Chan–Pak realization. The density statements transfer to parity of these marked packets along increasing prefixes.

## Ordinary aliquot sums along Hecke indices

**Corollary (PROVED).** Write $n=11^e m$, $11\nmid m$. Then
$$
 a_n\equiv\sigma(m)\pmod5,\qquad s(n)\equiv(e+1)a_n-n\pmod5.
$$
Indeed $a_p\equiv p+1\pmod5$ for good primes by the rational torsion. The good-prime Hecke recurrence for $a_{p^k}$ is the recurrence for $1+p+\cdots+p^k$ modulo 5. At the bad prime $a_{11}=1$, hence $a_{11^e}=1$; now use multiplicativity and $11\equiv1\pmod5$. The factor $e+1$ matters even at $n=11$. This congruence concerns the ordinary divisor sum, while Theorem 2 counts parity in the elliptic successor.

**Reproduction.** Run `python3 05-knowledge/results/artin_zeckendorf_aliquot_level11_20261130/LEVEL.py` from the repository root for independent finite checks of the odd-trace criterion, the ordinary aliquot congruence, the Fibonacci branch, the four local factors, and the asymmetric Artin examples.
