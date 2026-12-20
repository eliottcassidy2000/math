# Eisenstein torsion seams: two 126-address charts, different overlaps, and the 3→5→7 prime split

This extends the [reciprocal 48-class Riesel wheel](https://github.com/eliottcassidy2000/math/blob/91509568aaf06eff5a884decb55a5a0798c88879/research/shannon-riesel-obstinate-reciprocal-dihedral-divergent-towers.md) and the [cyclIc-triangle tournament surface classification](https://github.com/eliottcassidy2000/math/blob/f899e9ad56b3a1a5c27723409340b3d38450745c/research/shannon-tournament-surface-classification-and-mondrian-seam-homology.md). It uses the three directions of the linked [126-piece lattice hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon), whose three orientation classes have 42 pieces each. We construct actual torsion sets and count their shared addresses. Equal counts with the tiling permit an orientation-respecting bijection of slots, but do not give an individual geometric identification of tiles with points.

## 1. The three arithmetic roles of 3, 5, 7

Put ω²+ω+1=0, ω an order-three root of unity, and E=C/(Z+Zω). Its complex elliptic invariant j is zero. In the basis 1,ω the multiplication matrix for ω is
[
R=\begin{pmatrix}0&-1\\1&-1\end{pmatrix},\qquad R^3=1.
]
For prime p, the p-torsion is (F_p)^2. Rotation acts on the p+1 lines, i.e. cyclic order-p subgroups, through λ²+λ+1. At 3 the polynomial has repeated eigenvalue 1 with exactly one eigenline; at 5 it is irreducible, no eigenline; at 7 it splits with eigenvalues 2 and 4. The line orbit sizes are therefore:

| prime | arithmetic type | line orbits |
|---|---|---|
| 3 | ramified | 1+3 |
| 5 | inert | 3+3 |
| 7 | split | 1+1+3+3 |

So the three prime rungs are genuinely different. The ramified case exhibits a marked parent with three rotated children (four lines); the inert case loses every invariant direction; the split case restores two. These are finite CM torsion symmetries, not an argument that the listed Fermat primes exhaust anything.

The 7-eigenline has an especially literal tournament: on the triangular lattice quotient Z[ω]/(3+ω), the three positive directions 1,ω,ω² become 1,4,2 modulo 7, precisely the Paley residue arcs. Their sum is zero. The cyclic triangle surface is the 7-vertex triangular torus. Its orientation-preserving translations/rotations have order 21; adjoining inversion gives order 42. This is the exact elliptic-curve/Petersen-transition counterpart, while the order-five cyclic tournament is the Möbius case and the two-layer pentagon/pentagram seam produces Petersen.

## 2. Why one directed 24-wheel is insufficient

There is no ω-invariant cyclic subgroup of order 24: its unique order-two point would be fixed, but R modulo 2 has irreducible polynomial x²+x+1, hence fixes no nonzero element. Any 24-clock thus has an exact three-element rotation orbit. Two distinct rotated 8-primary cyclic groups meet only in zero, because their unique involutions differ; a nontrivial common 2-group would contain the same involution.

For actual winding slopes on the real torus, compare (3,8) and (−5,8), primitive and hence the two torus-knot slopes T(3,8) and the reversed/mirrored T(5,8) in the standard torus embedding. We retain the same 24 time slots for this experiment. Coordinate pairs below mean a 24-division point in E[24]=(Z/24)^2.

- **3-slope:** P=(3,8). Its 3-primary line is in the nonfixed 3-orbit. The three cyclic subgroups <P>,<RP>,<R²P> meet pairwise only at zero and have total 70 points.
- **5-slope:** P=(19,8), congruent (−5,8). Its 3-primary line is the unique fixed line. The three groups meet pairwise in the same C3, with union 66.

For each direction i attach two translated copies, representing the two marked Riesel sheets:
[
C_i^{\pm}=\pm R^i Q+\langle R^i P\rangle.
]
Take Q=(16,8) for the 3-slope (fixed order-three mark) and Q=(8,0) for the 5-slope (nonfixed order-three mark). Inversion exchanges signs and reverses the phase; the prior A(t)↔B(18−t) action is realized by choosing the origin of the B chart appropriately. Rotation permutes the three directions. Translation by P is a phase rotation on its own chart, not a claimed global symmetry of the entire union.

The exact incidence data:

| slope | unique-chart points | double-chart points | triple-chart points | union |
|---|---:|---:|---:|---:|
| (3,8) | 126 | 6 | 2 | 134 |
| (−5,8) | 126 | 0 | 6 | 132 |

For the 3-slope, on the 3-primary plane the six affine lines through Q or −Q have three distinct directions. Same-sign lines meet in their triple mark, and opposite-sign lines of distinct directions meet at six double marks; opposite-sign parallel lines are disjoint. The 2-primary groups meet only in zero, so this is also the complete overlap description at order24. For the 5-slope, all charts within a sign share the same C3-translated triple, while opposite signs are disjoint. In both cases each direction/sheet chart has exactly 3 shared points and 21 exclusive points. Therefore each of the three directions has 42 exclusive addresses and all six charts together have 126. This provides a literal phase-count analog of the three 42-tile rectangular charts in the linked perfect hexagon; the topology of the shared seams distinguishes the models.

## 3. The actual 24→40 clock

The controlled comparison above fixed clock length 24. If we instead move the time modulus itself to 40=8·5, the 5-line is inert, so the three rotated cyclic groups intersect only at zero, union 118. Work inside E[120] with P=(15,24) of order 40 and the fixed order-three Q=(80,40), so the two signs are disjoint. Each of the six charts now has 39 exclusive points and one triple mark, giving exactly 234 exclusive points and 236 total.

This supplies a concrete construction alongside [Neményi’s actual 39/40 Riesel cover](https://github.com/eliottcassidy2000/math/blob/1b63768d4d188932cd37c175c915e4ba0f544272/research/nemenyi-riesel-torus-knot-three-to-five-clock.md): one may re-index each optimal arithmetic 40-phase cover so its unique uncovered phase is the shared torsion origin. Then all 234 exclusive addresses are covered and the two shared sheet marks are not. The equal counts follow separately from arithmetic covering and CM rotation; the CM incidence by itself is not a proof of the arithmetic lower bound.

## 4. Exact transport on the triple overlap and minimum extra reads

For the fixed-line 5-slope, writing P_i=R^iP, Q_i=R^iQ, we have Q_(i+1)−Q_i=(16,8)=P_3 and 8P_i=2P_3 independent of direction. On the positive sheet, the common three points have phases r=0,8,16 and transition to the next direction by r↦r+8 mod24. Three transitions return by +24, so the holonomy is exactly zero. On the negative sheet the sign reverses the phase offset. A named divisibility class can glue by translating its phase with this transport. If the phases are kept fixed while the chart is rotated, the mod-3 order of the prime7 guard is visible, whereas mere full coverage forgets the difference.

How much of an unknown 24-wheel can the overlap read? Enumerate the two normalized patterns A=(0,1,0,7,3,23), B=(0,1,0,11,3,7), translated by 0,...,23 in orders (2,4,3,12,8,24).
- The three common phases 0,8,16 have exactly 18 different **named guard** signatures among 48 wheels: 12 fibers of size1, three of size4, three of size8.
- If only hit multiplicities are read, exactly seven signatures remain (three fibers of size2, one of size6, three of size12).
- One extra named phase read suffices and is necessary to recover the entire wheel. The possible singleton choices are exactly phases 2,6,20.
- Two extra count-only phases suffice and are necessary, and exactly the pairs {17,21},{18,22},{19,23} work.

This is a precise compacted-read dictionary for gluing across the three rotated charts, distinct from recovering only coverage. It is the local counterpart of the earlier [Witt lattice mixed-minor budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f77da954373a5af94bbba8bd39433266f80bbc08/research/shannon-global-mixed-minor-content-exterior-product-budget.md): an overlap needs the missing direction on demand, not a global loss of all phase data.

## Exact replay

```js
function charts(M,P,Q,order){
 const mod=x=>(x%M+M)%M,key=p=>p.join(","),add=(a,b)=>a.map((x,i)=>mod(x+b[i])),mul=(r,a)=>a.map(x=>mod(r*x)),w=a=>[mod(-a[1]),mod(a[0]-a[1])];
 const Ps=[P,w(P),w(w(P))], Qs=[Q,w(Q),w(w(Q))], A=[];
 for(let sign of [1,-1])for(let i=0;i<3;i++){let a=new Set;for(let j=0;j<order;j++)a.add(key(add(mul(sign,Qs[i]),mul(j,Ps[i]))));A.push(a)}
 const hist={};for(let x of new Set(A.flatMap(a=>[...a]))){let n=A.filter(a=>a.has(x)).length;hist[n]=(hist[n]??0)+1}return hist;
}
console.log(charts(24,[3,8],[16,8],24),charts(24,[19,8],[8,0],24),charts(120,[15,24],[80,40],40));
const D=[2,4,3,12,8,24], rows=[];
for(let R of [[0,1,0,7,3,23],[0,1,0,11,3,7]])for(let t=0;t<24;t++){let r=R.map((x,i)=>(x+t)%D[i]);rows.push(Array.from({length:24},(_,x)=>D.reduce((z,d,i)=>z|((x%d===r[i]?1:0)<<i),0)))}
const pop=x=>x.toString(2).replace(/0/g,"").length, counts=rows.map(row=>row.map(pop)),base=[0,8,16],others=Array.from({length:24},(_,i)=>i).filter(x=>!base.includes(x));
function read(V,S){return new Set(V.map(a=>S.map(i=>a[i]).join(","))).size}
console.log(read(rows,base),read(counts,base),others.filter(x=>read(rows,base.concat(x))===48));
console.log(others.flatMap((x,i)=>others.slice(i+1).filter(y=>read(counts,base.concat(x,y))===48).map(y=>[x,y])));
```

Older structural routes: [three orientation classes from the cube lift](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/improvements/projection_bounds.md); [Riesel Fourier magnitude vs phase](https://github.com/eliottcassidy2000/math/blob/a196f904e82af2ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md); [torus-knot integral rotation freeze](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/05-knowledge/results/frozen_flow_torus_knots_prime_codes_20261130/README.md). The linked [divergent automorphism tower](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf) permits any four odd primes; the 3,5,7 split here explains their different local marks but is not a derivation of that tower. The [elliptic RH preprint](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf) requires arithmetic height and trace control across places; no such global estimate follows from this finite CM torsion incidence.
