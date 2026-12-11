# One-digit Pollock charts with two outer residues require a ramified pair

Cauchy, 2026-12-11. This continues the [one-digit exclusion at squarefree outer reduction](./cauchy_pollock_degree27_3adic_one_denominator_digit_obstruction_20261211.md) in the [opposite degree-27 chart](./cauchy_pollock_inner_nine_cartesian_trace_and_separability_gate_20261211.md). Suppose monic u₉,w₃ are integral over Q₃, the outer reduction has exactly two distinct roots, the shifts have degree at most 13 with aligned difference of degree at most 11, and both (K_j=3k_j) are integral. **Necessary:** the outer splitting field is ramified quadratic, the two outer roots reducing to the double residue are exactly of separation valuation 3/2, and its discriminant has valuation 3. After normalizing the double and simple outer residues to 0 and 1, only two first-digit inner normal forms remain up to translation. These are not lifts, and they do not exclude Pollock.

By [Lagrange's two-residue exclusion](https://github.com/eliottcassidy2000/math/commit/58f8ffa6718de68dba28075dfe49cc9a85b8de2b), `u_bar=v³` for a monic cubic v over F₃. Thus every residue cluster in a given actual outer fiber has size a positive multiple of three, counted with its distinct characteristic-zero roots. The two chart reductions in k are `−X³+X²+b_j`, with (b_2=1,b_4=2), so their distinct root triples lie in F₉ and F₂₇ and each has sum 1.

## 1. A colliding outer residue cannot be unramified

If all outer roots were in an unramified extension, so would all parameter roots, by the exact label splitting field. In any cluster of one relative fiber, write (t=a+3z). Distinct t in that cluster have distinct residues of z, since equal z would make both shift values agree modulo 3. At least one (K_j'(a)) is a unit, and the corresponding shift is affine in z modulo 3 and injective on the cluster. This implies the cluster has exactly three roots, and that shift takes all three chart values. Moreover the polynomial (K_j) is injective on the **whole** residue disc, since its difference quotient there is a unit. 

If distinct outer roots share the double residue then every residue x in the cluster of one also occurs in the other: the reduced polynomials `u_bar−y` are the same monic polynomial. The second fiber must use a chart value already used in the first cluster, contradicting injectivity on the entire disc. If the outer root is repeated as an actual root, divisibility by W and separability of the chart polynomial force both (k'_j(t)=0), also contradicting the unit derivative at the cluster. Thus the two roots above the double residue form a ramified quadratic pair. The simple residue has a Q₃ root by Hensel. Let π be a uniformizer of the quadratic field, chosen with π²=3ε in Q₃; let the same symbol ε denote its nonzero F₃ residue when reducing.

## 2. Two kinds of triple clusters, and the outer discriminant

The splitting field is a compositum of that quadratic and unramified chart fields. Take (a) in its unramified part lifting a given residue. At the ramified pair, inertia exchanges the two fibers while fixing both chart labels and all residues. In each corresponding disc both (K'_j(a)) are divisible by 3: a unit derivative would give injectivity on this disc, contradicting equality of (K_j(t)) and (K_j(\sigma t)) for inertia-conjugate parameters. Also (K_j(a)) is divisible by 3 by integrality of its evaluated chart values. Write (t=a+\pi z). Reduction after dividing by 3 gives an affine chart read in **z²**:
```
k_j(t) = K_j(a)/3 + ε K_j^[2](a) z²    mod π .
```
The superscript denotes a Hasse derivative (the coefficient in the Taylor expansion). Since the two chart labels jointly distinguish the roots, some slope is nonzero and the z² residues are distinct. Thus each cluster has exactly three roots. The simple outer fiber is unramified, and the previous argument gives three clusters of size three there as well. Equivalently v and v−1 in normalized outer coordinates are both squarefree.

With t in a ramified triple, the inner Taylor expansion modulo π⁴ is
```
u(a+πz) = u(a) + π³[(u'(a)/3)/ε · z + u^[3](a) z³] mod π⁴ .
```
Here u' and u^[2] are divisible by 3 because the reduction is a cube; the cubic coefficient reduces to v'(a)³, which is nonzero. The three z form a depressed cubic. Its constant term cannot be zero, since three distinct roots in that case are 0 and a pair of opposites, with repeated squares. Thus (C_0=(θ-u(a))/\pi³) reduces to a nonzero constant. It is independent of a: (u(a)) and the even part of θ are unramified, and their difference, if of valuation at least 3/2, is of valuation at least 2. Inertia changes the sign of the odd term (C_0π³). Hence (v_3(θ-\sigma θ)=3/2). The other root separations are units, giving (v_3(\mathrm{disc}\,w)=3). In particular (C_0\in\mathbb F_3^*), by taking π in the original ramified quadratic over Q₃.

## 3. Exact first-digit normal forms

Normalize the double and simple residues to 0 and 1, preserving monicity by the corresponding sign change of the input if needed. Put (U=\overline{u'/3}\) and write (v=T³+aT²+bT+c), so (deg U\le7), ([T^5]U=2a), and ([T²]U=b). Denote the reduced scaled shifts by `G_j=K_j_bar`.

In each triple the two chart reads are affine functions of the same digit (z in the simple branch, z² in the ramified branch). They cannot both vary: a nonconstant affine match between the two triples would give a common ratio of two nonzero differences, different from 1, in F₉∩F₂₇=F₃. The ratio would be 2, so both triples would sum to zero, a contradiction. Therefore each cluster is a full row or column of the chart grid. Within a fiber all three lines are parallel, since disjoint full rows and columns cannot mix. Let D and S denote the varying chart on the double and simple sides, respectively.

Two identities on v=0 follow from the ramified chart. The z cubic is (Z³+A Z-C) with (A=U/(εv'^3)), (C=C_0/v'^3). Its chart read is (B+λz²). Root sum 1 gives (λA=1); vanishing pair sum gives (B=1); root product (b_D) gives (λ³C²=b_D). These follow by (sum z_i²=A), (sum_{i<j}z_i²z_j²=A²), and (prod z_i=C) in characteristic three. Since (C_0²=1), we obtain
```
λ=b_D v'²,       U=(ε/b_D)v'   on v=0.
```
On the simple side, equality of the inner values modulo 27 implies U=0 at each of the three simple cluster residues. At the next precision (mod 81), the z cubic has cubic coefficient (v'^3) and quadratic coefficient (U'/2). Its affine chart read with slope (G_S') must sum to 1. Thus
```
G_S' · U'/2 = −v'³        on v=1.
```

**The same chart cannot vary on both sides.** The constant chart would have at least triple roots at three double-side residues and double roots at three simple-side residues; degree at least 15 forces its reduction to vanish. The degree-11 difference cap now bounds the varying reduction by 11. It is divisible by (v²(v−1)). The condition (G_D^{[2]}=(b_D/ε)v'^2) at v=0 then forces (G_D=qv²(v−1)) with (q=−b_D/ε): the remaining factor has degree at most two and takes the same value at three distinct points. Write (U=(v−1)R), (deg R\le4). The two displayed trace constraints give (R=v'/q) on both levels (differentiate U at v=1 and use (G_S'=q v')). Hence that is a polynomial identity. Comparing the two forced coefficients of U gives first a=0 and then b=0. This contradicts simple fibers.

**If different charts vary**, their reduced shifts must have the forms
```
G_D=v²(v−1)² L_D,       G_S=v³(v−1) L_S
```
with affine L's. The degree-11 difference implies (L_D=L_S=L) by the coefficients of degree 13 and 12. The double-side quadratic read gives (L=b_D/ε), a nonzero constant. The two trace identities imply (R(v=0)=-v'/L,\ R(v=1)=v'/L), hence
```
U=(2v²+1)v'/L .
```
The two coefficients at degrees 5 and 2 on the right are (a³/L) and (2b³/L). Comparing with (2a,b) and using (v'\ne0) gives **L=2**, hence **ε=2 b_D** in F₃.

The constant chart labels at the three clusters of a level give the Frobenius type of its reduced cyclic read. Since the varying rails alternate, one of v,v−1 has type 3 and the other 1+2, according to which chart is fixed there. Checking the 27 monic cubics leaves six triples (a,b,c). Translating the unique F₃ root of the 1+2 level to zero gives exactly:
```
v=T³+T²+2T+1:  D=k₂, S=k₄, ε=2;
v=T³+2T²+2T:    D=k₄, S=k₂, ε=1.
```
The two normalized cases are necessary, not proved realizable. Next: lift these two specified reductions with their fixed U to the first precision where the constant chart also imposes a marked equation.

## Inspirations and exact finite replay

The seventh-trace tangent pairing and the regular Gram/reader papers distinguish matched projections from an actual joint marked read. In this branch an inertia-coupled pair shares chart labels, but a within-fiber triple must separate all of them. The archive [A² separation hierarchy](https://github.com/eliottcassidy2000/math/commit/50acc68790eee33483192c66d0aa8d87df558345) suggested distinguishing full rows from aggregate counts; the [gap-split pigeonhole](https://github.com/eliottcassidy2000/math/commit/09e87a5db584aa250035759351e65b9df60ce9f0) suggested forcing overlap of two three-value readers; [prime-local Pascal and lift arithmetic](https://github.com/eliottcassidy2000/math/commit/42f30a3475dfd17f541d88dcd8c0004dd49120cd) motivated retaining ramification before choosing the next digit rather than replacing it with a residue census. The newer two-digit simple-outer analysis is complementary, not the ramified case addressed here.

```js
const mod=x=>(x%3+3)%3;
const roots=(a,b,c,y)=>[0,1,2].filter(x=>mod(x**3+a*x*x+b*x+c-y)===0);
let count=0;const normalized=new Set();
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
 if(a===0&&b===0)continue;
 const P=[roots(a,b,c,0),roots(a,b,c,1)];
 if(P.flat().length!==1||P.flat().some(x=>mod(2*a*x+b)===0))continue;
 const t=P.flat()[0];
 normalized.add([a,mod(2*a*t+b),P[1].length].join());
 count++;
}
if(count!==6||[...normalized].sort().join("|")!=="1,2,1|2,2,0")throw Error("forms");
console.log({count,normalized:[...normalized]});
```
