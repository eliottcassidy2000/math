# Mazur's fifteen viewed from their cusps, and the polynomial boundary

2026-12-09. This extends the [3→5 torsion threshold](mazur_three_five_petersen_richelot_boundary_20261209.md), the [three arithmetic pentads](moore_mazur_contacts_20261129/TORSION.md), the [E7/Weierstrass split](mazur_two_sectors_e7_genus2_20261130/README.md), the [five-column binary clock](moore_nested_torsion_list_codec_20261201/README.md), and the [integral Kummer overlap](absolute_shtuka_kummer_torsor_overlap_20261209.md). A cusp is a degenerate elliptic curve with a marked level structure, not an example of rational torsion on a smooth elliptic curve.

## 1. Compute the actual arithmetic boundary, not just the number of points

Use \(C_n\) for a cyclic group and \(D_n=C_2\times C_n\) for the noncyclic groups in [Mazur's list](https://www.numdam.org/item/PMIHES_1977__47__33_0/). Their moduli curves are \(X_1(n)\) and \(X_1(2,n)\) respectively. On the Tate curve over a punctured disk, the primitive level-n point is
\[
 Q=\zeta_n^a q^{b/n},\qquad \gcd(a,b,n)=1.
\]
This standard cusp representation is equivalent to the divisor-index description in [Poonen et al., §8](https://math.mit.edu/~poonen/papers/riemann-roch.pdf#page=4) and the cyclotomic action in [Derickx's thesis](https://www.maartenderickx.nl/articles/Proefschrift.pdf#page=29). Monodromy sends \(T:(a,b)\mapsto(a+b,b)\); simultaneously negating the point does not change its isomorphism class. The geometric cusps are the resulting orbits, and the cusp width is the least positive number of applications of T returning up to that global sign, i.e. the cycle length on sign-quotiented marks. For even n, a second independent 2-point uses bits \((c,d)\in\mathbb F_2^2\setminus\{0,(a\bmod2,b\bmod2)\}\); monodromy also sends \((c,d)\mapsto(c+d,d)\), while simultaneous negation fixes these bits. A cyclotomic Galois element \(u\in(\mathbb Z/n)^\times\) sends \(a\mapsto ua\) and fixes b and the original two-bit mark. Choices of a branch of \(q^{1/n}\) only modify T-orbit representatives. A cusp is rational iff the entire orbit is fixed by these cyclotomic multipliers. This is a common-frame calculation, not a separate field label assigned at every width.

| Type | All geometric cusps | Rational cusps | Widths of rational cusps |
|---|---:|---:|---|
| \(C_1\) | 1 | 1 | 1 |
| \(C_2\) | 2 | 2 | 1,2 |
| \(C_3\) | 2 | 2 | 1,3 |
| \(C_4\) | 3 | 3 | 1,1,4 |
| \(C_5\) | 4 | 2 | 5,5 |
| \(C_6\) | 4 | 4 | 1,2,3,6 |
| \(C_7\) | 6 | 3 | 7,7,7 |
| \(C_8\) | 6 | 4 | 2,4,8,8 |
| \(C_9\) | 8 | 3 | 9,9,9 |
| \(C_{10}\) | 8 | 4 | 5,5,10,10 |
| \(C_{12}\) | 10 | 4 | 2,6,12,12 |
| \(D_2\) | 3 | 3 | 2,2,2 |
| \(D_4\) | 4 | 4 | 2,2,4,4 |
| \(D_6\) | 6 | 6 | 2,2,2,6,6,6 |
| \(D_8\) | 10 | 4 | 8,8,8,8 |

**Two integers recover all fifteen types:** the largest rational width and its multiplicity. The first is the exponent n, and at the four shared values \(n=2,4,6,8\), the multiplicities for \(C_n,D_n\) are respectively \((1,3),(1,2),(1,3),(2,4)\). Even the pair “exponent, number of rational cusps” fails for \(C_8,D_8\): both give (8,4). This is a geometry-defined decoder rather than a bijection chosen between two sets of fifteen names.

The same calculation puts nearby excluded groups in context. At prime level \(p\ge5\), the only rational cusps of \(X_1(p)\) are the \((p-1)/2\) width-p cusps. The other \((p-1)/2\) width-one cusps are one orbit over \(\mathbb Q(\zeta_p)^+\). Thus \(X_1(5)\) has two rational cusps and a rational open family, while \(X_1(11)\) has five rational cusps and no rational interior. The latter conclusion is arithmetic, not a consequence of counting the boundary. The same distinction applies to the [excluded full-two levels 10 and 12](mazur_three_five_petersen_richelot_boundary_20261209.md).

### The dyadic gluing defect at level 8

Forgetting the second 2-point gives a degree-two map \(X_1(2,n)\to X_1(n)\) for even n. At an odd-width cusp the monodromy swaps the two added 2-point choices, so the lift is one cusp of twice the width. At an even-width cusp both choices are fixed by geometric monodromy, so the lift is two cusps of the same width; those two may still be Galois-conjugate. Indeed on the 2-kernel an odd power of T acts as a nontrivial transvection and fixes the already-marked 2-point (it is a power of Q), hence exchanges the other two. An even power acts trivially there.

At \(n=8\), the rational width-two cusp can be represented by \((a,b)=(1,4)\). The translating exponent needed to compare a cyclotomic multiplier \(u=3,5\) with the original mark is odd, even after allowing simultaneous sign; it switches the two extra marks. For \(u=1,7\) it is even. So this pair over the rational cusp is defined over \(\mathbb Q(\sqrt2)\). At the rational width-four cusp use \((1,2)\); a comparison exponent has the parity of \((u-1)/2\), so \(u=3,7\) switch and \(u=1,5\) fix, giving \(\mathbb Q(i)\). The already nonrational width-one pair downstairs ramifies to a width-two pair over \(\mathbb Q(\sqrt2)\). The four rational width-eight lifts complete the count of ten. In particular **the width-two comparison uses the same quadratic character \(\{1,7\}\) versus \(\{3,5\}\) as the eighth-root Wang cocycle in the previous Kummer checkpoint**. They are distinct torsors with the same marked quadratic character, not the same curve.

## 2. Put the archival partitions on the same ledger

Let \(\mathcal R=\{C_1,C_2,C_3,C_4,C_6,D_2,D_4,D_6\}\), the **eight** whose cusps are all rational. Its complement has seven. Intersect with actual arithmetic or with explicitly chosen geometry:

| Older split | Bins | Number in \(\mathcal R\) in each bin |
|---|---|---|
| Rational 2-rank | odd cyclic 5 / even cyclic 6 / noncyclic 4 | 2 / 3 / 3 |
| [Single-board / signed-board test](torsion_ogg_sporadic_tournament_atlas_20261208.md#2-point-groups--single-boards-then-signed-boards) | unsigned 5 / needs converse 3 / impossible even signed 7 | 2 / 2 / 4 |
| 2-adic order of the group | \(v_2=0,1,2,3,4\) gives 5 / 3 / 4 / 2 / 1 | 2 / 2 / 4 / 0 / 0 |
| [Two stars and a pentagon](moore_mazur_contacts_20261129/TORSION.md) | augmented noncyclic pentad A / augmented non-K3 pentad B / order-at-most-four pentad C | 4 / 1 / 5 |
| [PPVW historic asymptotic rank heuristic](torsion_thresholds_square_sum_20261129/README.md) | threshold-2 block \(C_9,C_{10},C_{12},D_8\) | 0 of 4 |

The three pentads in the fourth row overlap and are not a partition. In particular C lies entirely in \(\mathcal R\), and \(\mathcal R=C\cup\{C_6,D_4,D_6\}\). All four non-K3 types lie outside \(\mathcal R\); so do \(C_5,C_7,C_8\). The identical threshold-2 block in the last row is a comparison of memberships, not a claim about ranks predicted by cusps. The common geometry of the [5+10 odd/even star and 9+6 root-lattice cut](mazur_two_sectors_e7_genus2_20261130/README.md) really is a pair of quadratic refinements on the same genus-two module. But the old note proves its odd star is incompatible with keeping both forced pentad stars in that labeling. The new cusp partition is intrinsic and does not resolve that label conflict by fiat.

## 3. Fueter–Pólya: three different questions and one new boundary test

The two negative statements are indeed in the public [FueterPolyaConjecture.lean archive](https://alpo.ge/statements_only.tar.gz), items (b) and (d) of the [mathematical index](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/). The archive contains statements, not proofs. The neighboring FueterPolyaExplicit file concerns an **injection** on \(\mathbb Q^2\), which is compatible with no bijection. Classical Fueter–Pólya is a uniqueness statement for quadratic pairings on \(\mathbb N^2\), not an obstruction to exact image on the full signed lattice. Ordinary set-theoretic bijections say nothing either.

**The rational bijection has a real conditional route.** [Bresciani's Theorem C](https://arxiv.org/abs/2101.01090) derives no rational polynomial bijection from weak Bombieri–Lang, while [Poonen](https://arxiv.org/abs/0902.3961) conditionally proves the existence of an injection. In Bresciani's §4, Hilbert irreducibility forces a geometrically integral general fibre of a putative bijection. The genus-zero and genus-one cases are ruled out unconditionally. For genus one, if the unique affine rational point is supplemented by at most N boundary points, multiplication on the relative elliptic curve by a uniform integer kills every rational point on that fibre after a fixed covering of the torsor. Their union cannot then be dense in the whole rational surface. In higher genus the conditional theorem supplies a rational section; uniqueness traps all rational points over an open base in the proper image of that section. This is why a proof of the announced weak Bombieri–Lang output would already give the stated negative rational-bijection result, without treating the statement file as the proof.

**The integer-image problem needs a different argument.** Here is the exact elementary obstruction in degree at most two. A nonconstant affine-linear polynomial is unbounded below on \(\mathbb Z^2\). For a quadratic bounded below there, the homogeneous quadratic form is positive semidefinite (test integer rays and use density of rational slopes). If it is rank one, its rational null direction must kill the linear part as well, so the polynomial depends on one integral linear coordinate and its value count is \(O(\sqrt X)\). If it is positive definite, complete the square over \(\mathbb Q\). At every odd prime outside a finite set where the binary form is anisotropic over \(\mathbb F_p\), any nonzero represented \(P(x,y)-c_0\) has even valuation. Indeed its two shifted coordinates are p-integral, and reduction mod p forces simultaneous divisibility whenever the form vanishes; iterate. Such primes form the nontrivial splitting character of the discriminant (negative over the reals) and have divergent reciprocal sum by Dirichlet for progressions. Even a single such prime deletes the \(p-1\) residue classes modulo \(p^2\) in which \(v_p(n-c_0)=1\); CRT over finitely many such primes then gives upper density bounded by the product of \(1-(p-1)/p^2\), hence zero on letting the prime set grow. This fleshes out the quadratic-reciprocity route [recorded by Jaffer](https://people.csail.mit.edu/jaffer/ZxZtoN/). On the rational-bijection side, degree two already fails by restricting to a rational line on which the quadratic term is nonzero: the two rational parameters symmetric around the rational vertex collide.

**A quantitative cusp concentration lemma in higher degree.** Let \(P\in\mathbb Q[x,y]\) be bounded below on \(\mathbb Z^2\), with degree \(d\ge4\), and let \(P_d\) be its leading form. It is nonnegative on real directions by the same integer-ray argument. If \(P_d\) is positive definite, there are only \(O_P(X^{2/d})\) values up to X. Otherwise its zero directions on the unit circle are finite. Let m be their maximal vanishing order. For any represented \(0\le n\le X\), except at most \(O(X^{5/6})\) values which have a representative with Euclidean radius at most \(X^{5/12}\), *every* representative lies within angular distance
\[
 O_P(X^{-5/(12m)})
\]
of a zero direction. Proof: the short ball has \(O(X^{5/6})\) lattice points. At radius \(R>X^{5/12}\), writing \(e=(x,y)/R\), we get \(0\le P_d(e)\le X/R^d+O_P(1/R)=O_P(1/R)\), since \(d\ge4\) gives \(R^{d-1}\ge X\). The local lower bound by a constant times the mth power of angular distance gives the claim. Thus a would-be full signed-lattice surjection must get almost all its values from shrinking sectors at infinity. This does not count the values *inside* those sectors. The example \((x-y^2)^2+y(y+1)\) has a degenerate quartic direction and real lattice escape, yet the integral Jacobian-one change \((x,y)\mapsto(x-y^2,y)\) reduces it to a quadratic and rules out surjectivity. Not every visible cusp is an essential arithmetic one.

The comparison between the two strands is about **counting the correct interior after preserving the boundary map**. In the modular calculation the cusp orbits and their fields can be computed explicitly, but rational torsion requires points away from them. In the polynomial problem the only possible remaining source of dense range lies in increasingly thin cusp sectors; the missing step is a value-counting theorem after resolving those sectors, not the nondegenerate quadratic or radial estimate.

## Replay of the cusp table (JavaScript)

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function calc(n,full) {
  const mk=(...s)=>s.join(",");
  const units=Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1);
  const left=new Set(), out=[];
  for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(gcd(gcd(a,b),n)===1) {
    if(!full)left.add(mk(a,b,0,0));
    else for(const [c,d] of [[1,0],[0,1],[1,1]])
      if(c!==a%2||d!==b%2)left.add(mk(a,b,c,d));
  }
  while(left.size) {
    const [a,b,c,d]=left.values().next().value.split(",").map(Number);
    const orbit=new Set();let w=0;
    for(;;w++) {
      const e=(a+w*b)%n, f=full?(c+w*d)%2:c, x=mk(e,b,f,d);
      if(orbit.has(x))break;
      orbit.add(x);orbit.add(mk((n-e)%n,(n-b)%n,f,d));
    }
    const fixed=units.filter(u=>orbit.has(mk(u*a%n,b,c,d)));
    out.push({w,r:fixed.length===units.length,fixed});
    for(const x of orbit)left.delete(x);
  }
  return out;
}
const levels=[...[1,2,3,4,5,6,7,8,9,10,12].map(n=>[n,false]),
               ...[2,4,6,8].map(n=>[n,true])];
const e=levels.map(([n,b])=>calc(n,b));
const check=b=>{if(!b)throw Error("cusp check")};
check(e.map(x=>x.length).join()==="1,2,2,3,4,4,6,6,8,8,10,3,4,6,10");
check(e.map(x=>x.filter(y=>y.r).length).join()==="1,2,2,3,2,4,3,4,3,4,4,3,4,6,4");
check(new Set(e.map(x=>{
  const y=x.filter(z=>z.r).map(z=>z.w), n=Math.max(...y);
  return [n,y.filter(z=>z===n).length].join(",");
})).size===15);
const quad=calc(8,true).filter(x=>!x.r).map(x=>x.w+":"+x.fixed.join(",")).sort();
check(quad.join(";")==="2:1,7;2:1,7;2:1,7;2:1,7;4:1,5;4:1,5");
check(calc(11,false).filter(x=>x.r).length===5);
check(calc(10,true).filter(x=>x.r).length===6&&calc(12,true).filter(x=>x.r).length===4);
~~~
