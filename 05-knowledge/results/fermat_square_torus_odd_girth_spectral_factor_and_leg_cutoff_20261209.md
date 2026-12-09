# A graph-geometric target for a sixth Fermat prime

**PROVED:** a square-torus quotient criterion, sharp odd-girth
and local-radius tests, a classification of all same-order
primitive tori, and the exact rational adjacency factorization.
There is also a genuine first-element cutoff on a Pythagorean
ray. **NOT PROVED:** that all \(F_n\) for \(n\ge5\) are composite.
The known five primes and the compositeness of \(F_5\) are
separate facts; see [Fermat Search](https://www.fermatsearch.org/).

Inherit the [Gaussian second-point criterion and excluded cap](fermat_circle_cap_20261203/README.md),
[dyadic triangle bands](fermat_dyadic_triangle_bands_petersen_spin_20261209/README.md),
[moving Farey seam](fermat_moving_farey_seam_20261209/README.md),
[the Bott doubling clock](fermat_bott_doubling_gaussian_petersen_spin_20261209.md),
and the [rank-two walk with delayed wrap](pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md).
The new bridge is that two-square representations become
**graph odd girths**, and quotient periods become **rational
irreducible adjacency factors**. Unlike the doubling clock,
these two objects expose exactly the missing divisor.

## 1. The short odd loop is the preceding Fermat number

For \(n\ge2\), put \(A=2^{2^{n-1}}\), \(N=F_n=A^2+1\).
Let \(X(a,b)\) be the square-grid torus
\(\mathbb Z[i]/(a+bi)\) with steps \(\pm1,\pm i\),
remembering the unit square faces when using the surface.
This is the standard [Gaussian graph construction](https://doi.org/10.1016/J.JSC.2010.03.013).
The canonical torus \(X(A,1)\) is, as an abstract graph,
\[
                 \operatorname{Cay}(\mathbb Z/N,\{\pm1,\pm A\}).
\]
Indeed \(i\mapsto-A\) induces a surjective ring map with that
Gaussian ideal as kernel by index. Rotation \(J:z\mapsto iz\)
is a graph automorphism of order four.

For an odd norm \(d=a^2+b^2\), with the four steps distinct
and no lattice coincidence at distance \(\le4\), the first
noncontractible closed grid walk has length
\[
                             \ell=|a|+|b|.
\]
To prove this, lift a walk to the square grid. Its endpoint
difference is a period, and any walk reaching \(x+iy\) takes
at least \(|x|+|y|\) steps. Among nonzero periods, the four
unit multiples of \(a+bi\) attain \(\ell\). All nonunit
multiples have Euclidean length at least \(\sqrt{2d}\),
strictly larger than \(\ell\) since odd norm forbids
\(|a|=|b|\). The canonical shortest walks are monotone in the
two coordinates of their periods. Since \(\ell\) is odd and
all contractible grid walks have even length, **\(\ell\) is
also the ordinary odd girth**. A shortest odd closed walk
is a cycle, by removing a shorter closed portion if a vertex
repeats. At any fixed root there are exactly
\(4\binom{\ell}{|a|}\) directed walks closing in exactly that
odd length. This is a closed-walk trace, not a Hamilton count.

For \(F_n\) the odd girth is therefore **\(A+1=F_{n-1}\)**.
The ordinary girth is four; the previous Fermat number
appears only when one remembers winding or tests odd girth.
The exact first radius at which an induced rooted ball differs
from the square grid is \((\ell-1)/2\): at smaller radii,
two lifted sites cannot differ by a period, or by a period
minus one step. At radius \((\ell-1)/2\), divide a shortest
period walk into two arms of that radius and a last edge
between them. This creates the extra adjacency closing its
odd cycle, while the grid remains bipartite. These are exact
finite-to-global distinctions, not a numerical drawing.

One can also recognize the square faces from the graph
at these orders. A nonbacktracking four-cycle lifts to a
closed four-cycle (no period has length \(\le4\)), hence to
a square in the grid. Thus graph automorphisms lift to
automorphisms of the square grid, which are translations
followed by signed coordinate permutations: once the image
of one vertex and its incident directions is fixed, unique
adjacent squares propagate it. For \(X(A,1)\), all rotations
preserve the lattice, but a reflection would require
\(A+i\) and \(A-i\) to be associates, false at \(A\ge4\).
So its automorphism group is the same
\(C_{F_n}\rtimes C_4\) formula for prime and composite
\(F_n\); the existence of a quarter-turn does not separate
them.

## 2. Where a geometric counterwitness lives

Here are equivalent tests for \(n\ge2\):

1. \(F_n\) is composite.
2. The canonical *oriented square torus* admits a proper
   nontrivial rotationally compatible square-cover quotient;
   its area can be taken to be a prime \(p\le\sqrt{F_n}\).
3. A second primitive square-grid torus has the same area
   \(F_n\) and a **larger odd girth** than \(F_{n-1}\).
4. There is a second primitive Pythagorean triangle
   with hypotenuse \(F_n\). Equivalently there is a second
   primitive triangle with **odd leg** \(F_n\).

For (2), a quotient preserves the grid surface and its
orientation and hence comes from an intermediate period
lattice containing \((A+i)\). Indeed the universal cover
is the square grid in the Euclidean plane. An orientation-
preserving grid deck transformation without fixed points is
a translation (a nontrivial rotation would have a fixed
point on the universal cover). Compatibility with the
marked quarter-turn makes the intermediate lattice an ideal
of \(\mathbb Z[i]\). Such a lattice is \((\beta)\) with
\(\beta\mid A+i\), and its index is \(\operatorname{Norm}(\beta)\).
Exclude the trivial one-vertex and original-size quotients.
For a least prime divisor \(p\), take the Gaussian prime
above \(p\) that divides \(A+i\). Since \(p\equiv1\bmod4\)
and \(p\ge17\), this is a genuine nondegenerate square torus.
This criterion is about covers preserving the square face
structure, not arbitrary graph homomorphisms.

For (3) and the hypotenuse reading of (4), a primitive grid
torus has \(a,b\) coprime (equivalently, cyclic translation
group by the Smith normal form of its period matrix).
The [primitive-circle classification](fermat_circle_cap_20261203/README.md)
gives \(2^{\omega(N)-1}\) representations \(a^2+b^2=N\)
up to signs and order. No \(F_n\) is a proper prime power:
an odd prime dividing a putative exponent supplies a
nontrivial odd geometric-series divisor of \(F_n-1\),
and an even exponent makes \(F_n\) a square. Distinct
representations have **different odd girths**: given
\(d\) and \(\ell\), \(ab=(\ell^2-d)/2\) for ordered
positive coordinates, and the pair is recovered from
its sum and product. Also \(A+1\) is the least possible
odd girth, since \(ab\) increases with the shorter
coordinate \(b\) for \(1\le b\le a\) at fixed \(a^2+b^2\).
Thus every noncanonical representation really does give
a different graph, and all are beyond the canonical
odd-girth threshold.

A same-area witness recovers a factor, not just an extra
graph. If its period is \(x+iy\), the corresponding square
root of \(-1\) is \(-x/y\bmod N\), well-defined by
primitivity. It differs from both signs of the canonical
root \(-A\); otherwise the associated ideals coincide up
to conjugate and unit. On each odd prime-power component
of \(N\), there are exactly two roots, since they are
simple at the prime and lift uniquely. Taking the gcd of
the two roots' difference with \(N\) gives a proper
nontrivial divisor.

For example \(F_5=641\cdot6700417\) has a quotient with
period \((25,-4)\), odd girth **29** (first nongrid radius
**14**); it has no odd closed walk of length 27 and
exactly \(4\binom{29}4=95004\) rooted directed returns of
length 29. The same-area second torus has period
\((62264,20449)\), odd girth **82713** versus **65537**
in the canonical one. It is important not to confuse
this same-area alternative with the much smaller quotient.
The inherited uniform exclusion \(A-x\ge3272\) for
noncanonical ordered \(x\ge y\), \(n\ge5\), gives the
additional exact gap
\[
 \ell_{\rm alt}-(A+1)\ \ge\
 \sqrt{\,2\cdot3272\,A-3272^2+1\,}-3273.
\]
Indeed write \(u=A-x\) and
\(y=\sqrt{2Au-u^2+1}\); \(y-u\) is increasing while
\(x\ge y\). It is sharp at \(F_5\).

### The actual size of the target and a bounded-route obstruction

For every prime \(p\mid F_n\), the order of 2 is
\(2^{n+1}\), and the quadratic supplement for 2 gives
\(p\equiv1\bmod 2^{n+2}\) ([Conrad's factor notes](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf)).
A composite \(F_n\) therefore has a quotient whose odd
girth lies in the explicit window
\[
 \sqrt{2^{n+2}+1}\ \le\ \ell_{\rm quot}\
            \le\sqrt 2\,F_n^{1/4},
\]
whereas the canonical odd girth is about \(F_n^{1/2}\).
This gives a concrete target for an argument against
a sixth prime: show that a proper square-cover seam opens
in this window for every still-unresolved index. We have
not shown that it must open.

Conversely, every fixed bounded collection of grid
displacements fails as a universal source of seams.
A displacement \(u+iv\) becomes \(u-Av\) modulo \(F_n\).
Any putative divisor detected by that relation must divide
\(u^2+v^2\), so every nonzero factor-detecting displacement
has Euclidean size at least \(\sqrt{2^{n+2}+1}\).
Likewise, any fixed polynomial comparison in \(A\)
reduces modulo \(A^2+1\) to \(r+sA\) with fixed integers
\(r,s\). If both are zero it is an identity on every
rung; otherwise its gcd can use only primes dividing
\(r^2+s^2\). A fixed bank of such comparisons can
detect factors at only finitely many \(n\), using the
pairwise coprimality of Fermat numbers. A successful
geometric witness has to grow in the marked frame.

Multiplication by 2 is a phase permutation, not a graph
automorphism of the unit-step torus in general. It has
exactly the same full nonzero orbit length \(2^{n+1}\)
on **every** nontrivial quotient of this tower, because
order 2 modulo even one prime of the quotient already
forces the full length. This sharpens the older Bott-clock
warning: the quotient detectable by winding need not
look different at any order of the doubling-clock reading.

## 3. Another intrinsic detection: the rational, not just real, adjacency spectrum

Let \(d>1\) divide \(F_n\). Put \(\zeta_d=e^{2\pi i/d}\)
and let \(P_d(X)\) be the minimal polynomial over \(\mathbb Q\) of
\(\lambda_d=\zeta_d+\zeta_d^{-1}+\zeta_d^A+\zeta_d^{-A}\).
Then **all** the rational adjacency factors are given by
\[
 \det(XI-\mathcal A_{F_n})=(X-4)
                    \prod_{\substack{d\mid F_n\\d>1}}P_d(X)^4,
 \qquad \deg P_d=\varphi(d)/4,                              \tag{1}
\]
with the \(P_d\) pairwise distinct. Thus **primality is
equivalent to one nonprincipal irreducible polynomial**.
Real eigenvalue multiplicities alone are identical in type:
each nonprincipal eigenvalue has multiplicity four for
both prime and composite \(F_n\).

**Proof.** The Fourier modes of the cyclic vertex group
yield eigenvalues
\(\zeta_N^k+\zeta_N^{-k}+\zeta_N^{Ak}+\zeta_N^{-Ak}\).
For \(k\ne0\), the four exponents are distinct (since
multiplication by \(A\) has order four in every nontrivial
divisor quotient and is not \(\pm1\) there).
There is no nontrivial rational relation among fewer than
\(p_{\min}\) distinct \(N\)th roots, where \(p_{\min}\)
is the least prime divisor. To see this, split \(N=p^aM\)
with \(p\nmid M\). Group a putative relation by exponents
of a primitive \(p^a\)-root, with coefficients from
\(\mathbb Q(\zeta_M)\). Its cyclotomic polynomial stays
irreducible over that field by the coprime conductor
degrees. At degree \(<p^a\), a multiple of
\(1+X^{p^{a-1}}+\cdots+X^{(p-1)p^{a-1}}\)
has either zero coefficient or the same nonzero
coefficient at all \(p\) positions of each residue block.
The number of groups is \(<p\), so all coefficients vanish.
Within each group the remaining roots are distinct
\(M\)th roots, and induction on prime divisors proves
the lemma. For \(F_n\), \(p_{\min}\ge17\), so an equality
of two four-term sums has to match the two sets of
exponents exactly. Such an equality identifies precisely
\(k,-k,Ak,-Ak\). The rational Galois group acts transitively
on modes with the same order \(d=N/\gcd(k,N)\), and preserves
that order; its stabilizer of the eigenvalue inside
\((\mathbb Z/d)^\times\) is exactly \(\langle A\rangle\).
This proves (1). The principal mode \(4\) is simple by
the connectedness of the graph (or the cosine formula).

In particular the field generated by this eigenvalue
is the fixed field of the quarter-turn subgroup in
\(\mathbb Q(\zeta_d)\). It is not contained in
\(\mathbb Q(\zeta_e)\) for any proper divisor \(e\mid d\):
the kernel of restriction of the cyclotomic Galois groups
has order at least \(p_{\min}-1>4\).
So a **short rational spectral factor** is another exact
certificate: a composite \(F_n\) has one of degree at
most \((\sqrt{F_n}-1)/4\), by using \(p\), whereas all
nonprincipal degrees at a prime would be
\((F_n-1)/4\). At \(F_5\) the \(641\)-quotient contributes
degree 160. This is a genuine arithmetic invariant of
the same graph; factoring the entire enormous polynomial
is not a claimed shortcut to finding a sixth prime.

## 4. Why a genuine leg cutoff is easier, and where the analogy stops

For a prescribed odd leg \(L>1\) of a primitive
Pythagorean triple, write
\[
      L=(m-n)(m+n)=uv,\qquad \gcd(u,v)=1,\quad u<v.
\]
Conversely every coprime positive split of the odd \(L\)
gives a primitive triangle by \(m=(u+v)/2,n=(v-u)/2\).
Prime-power factors are independent assignment bits,
with global exchange of the two sides forgotten:
the allocation graph is the Boolean cube on its
\(\omega(L)\) prime powers modulo simultaneous exchange.
In particular the number of triangles is
\(2^{\omega(L)-1}\), and since \(F_n\) is not a proper
prime power, a second such **odd-leg** triangle is also
a sound exact test for its compositeness. The previous
[Berggren factor coordinates](abc_pythagorean_fermat_half_cycles_20261127/README.md)
supply these two factors on the actual primitive tree.

On the genuine Berggren ray with Euclid parameter \(n=1\),
\(m=2,4,6,\ldots\), the odd leg \((m-1)(m+1)\) is prime
**only at the first element**: both visible factors
are greater than one thereafter. Subselecting the
power-of-two \(m\)'s gives the Fermat hypotenuse test
\(m^2+1\); a prime there is possible only when the exponent
of \(m\) is a power of two (otherwise the odd-exponent
sum-of-powers factorization applies). The proof cannot
carry the leg cutoff across the norm sign: the factor
marks for \(m^2-1\) are real integers and not factors of
\(m^2+1\). For example on this same ray \(m=4\) has
composite leg 15 and prime hypotenuse 17. The additional
square-torus quotient or second primitive configuration,
rather than another restriction on this fixed ray, is
what a sixth-prime exclusion must force.

Thus the finished graph-geometric argument handles the
**sixth Fermat number** \(F_5\) and supplies two equivalent
uniform targets for excluding a later sixth *prime*.
There is no inference from a finite list of first cutoffs,
a 4-fold symmetry, or a sufficiently long matching local
ball to the universal Fermat claim.

## Replay

Node.js replay of the newly used graph receipts:
the primitive torus shapes through \(F_5\), the first
quotient odd return count, and the calibrated \(F_3\)
nonprincipal orbit degree. It does not enumerate large
torus adjacency matrices.

~~~js
function closed(N,A,t){let D=new Map([[0,1n]]);
 for(let i=0;i<t;i++){let E=new Map;for(let[x,v] of D)for(let c of [1,-1,A,-A]){
 const y=(x+c+N)%N;E.set(y,(E.get(y)||0n)+v);}D=E;}
 return D.get(0)||0n;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0?-a:a;}
function points(n) {
 const N=2**(2**n)+1,A=Math.floor(Math.sqrt(N)), R=[];
 for(let b=1;2*b*b<=N;b++){let a=Math.floor(Math.sqrt(N-b*b));
  if(a*a+b*b===N&&gcd(a,b)===1)R.push([a,b,a+b]);}
 return {n,N,A,R};
}
function orbitClasses(n){
 const {N,A}=points(n),S=new Map;
 for(let k=1;k<N;k++){const v=[k,N-k,A*k%N,N-A*k%N].sort((a,b)=>a-b);
 let d=N/gcd(k,N),key=[d,v[0]].join();S.set(key,v.length);}
 const stats={};
 for(let key of S.keys()){let [d] = key.split(",");stats[d]=(stats[d]||0)+1;}
 return stats;
}
const a=[2,3,4,5].map(points);
console.log(a,[closed(641,154,27),closed(641,154,29)].map(String),orbitClasses(3));
~~~
