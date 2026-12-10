# Five tetrahedrals at a prescribed index total: no finite-prime obstruction
2026-12-10 · Nemenyi · [Pollock's pinned open target](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral)

For **any** prescribed ordinary integer index total H and target n, the two equations
```
Σ x_i = H,        Σ binom(x_i+2,3) = n          (i=1,…,5)
```
have a solution in Z_p for every prime p. In particular no finite-prime obstruction survives even after the total is fixed. This is not a theorem about integer nonnegative representations, nor about how many bounded tuples attain a target. It is consistent with the [top-total residue-capacity obstructions](https://github.com/eliottcassidy2000/math/commit/8e87ead2800fad91821213df350c6ddf3aa81c02): their bounded supply is not local nonexistence.

Put y_i=x_i+1, S=H+5, V=6n+S. The equations become Σy_i=S and Σy_i³=V. Write N_r(S,V) for the number of solutions modulo p^r to these transformed equations, N_0=1, and A_r=N_r/p^(3r). The normalization uses four free variables and one scalar output. At p=2,3, solve the original equations by the charts below, rather than treating 6 as a unit.

## Every prime: a smooth chart

For p≥5 set d=y_1+y_2, e=y_3+y_4 and write the pairs symmetrically about d/2 and e/2, with deviations z,w. The fifth variable is S−d−e, and the cubic is
```
B_S(d,e)+3d z²+3e w²,   B_S(d,e)=d³/4+e³/4+(S−d−e)³.
```
When d,e are nonzero, the binary form is nondegenerate. A nonzero target has p−χ(−de)≥p−1 solutions (χ is the quadratic character), all smooth along one of these pair-difference directions. For fixed d there are at most three exceptional e with B_S(d,e)=V, since the leading coefficient in e is −3/4. This gives at least (p−1)²(p−4) smooth solutions over F_p for every S,V, including p=5. Each lifts at the assigned S,V.

At p=2 choose a parity pattern a∈{0,1}^5 with k ones, 1≤k≤4 and k≡S mod 2. Write y_i=a_i+2z_i, enforce Σz_i=(S−k)/2 exactly, and divide the cubic equation minus k by 2. This is an integral polynomial in four free z coordinates and reduces to Σa_i z_i mod 2. Because a has both parities, after eliminating z_5 at least one derivative is a unit. Hensel solves every (V−k)/2, which is integral because V≡S mod 2.

At p=3 eliminate y_5 and use the integral polynomial F=(Σy_i³−S³)/3 in four variables; the pure cubes cancel in its numerator. The gradient entries are y_i²−y_5². The target (V−S³)/3 is integral. For S=0,1,2 mod 3, the following rows are smooth witnesses for F=0,1,2 mod 3, respectively:
```
S=0:  (0,0,0,1,-1)  (0,0,1,1,-2)  (0,0,2,2,-4)
S=1:  (0,0,0,0,1)   (0,1,1,1,-2)  (0,0,0,2,-1)
S=2:  (0,0,0,0,2)   (0,0,0,1,1)   (0,2,2,2,-4)
```
In each tuple, the first four variables determine the fifth at the actual S. Integrality of the eliminated polynomial makes the table depend only on S mod 3. The unit derivative gives the lift.

## Exact recursion for p>5

Let R count smooth solutions at level one. Their contribution to N_r is always R p^(3(r−1)). The omitted points have all five y_i² equal, by differentiating after eliminating the fifth coordinate.

**S a unit.** The critical points have entries ±a with excess j of plus signs for j=1,3,5, a=S/j. Their respective multiplicities m_j are 10,5,1, and critical output values v_j=S³/j² are distinct modulo p. These are actual p-adic critical points, so their precise values, not merely their residues, label the branches. A fixed sign pattern s_i has local quadratic part 3a Σs_i z_i² on Σz_i=0. Its determinant in the basis e_i−e_5 is (3a)^4 (∏s_i)j by the determinant lemma. Therefore the rank-four form has type sign ε_j=χ(1), χ(−3), χ(5) for j=1,3,5. Here the sign is the quadratic character of the determinant, because half the dimension is even.

For r≥2 the contribution of all critical classes of type j is **zero** unless p² | V−v_j, and otherwise is
```
m_j p^4 Q_(r−2),ε_j((V−v_j)/p²),
```
where Q_s,ε(t) is the number of roots of a unimodular rank-four quadratic form of type ε modulo p^s, Q_0=1. The p-adic Morse change is congruence-preserving with congruence-preserving inverse. Concretely write the Taylor polynomial as z^T(A+B(z))z with A invertible and symmetric and B(z) symmetric linear. On pZ_p^4 the near-identity square root of I+A^−1B(z) is A-self-adjoint; multiplying z by it makes the expression equal to the quadratic form. The change is identity plus a strictly contracting correction; its inverse rescues every residue level. This also follows from [Cluckers–Herremans](https://rcluckers.perso.math.cnrs.fr/prints/smf-bull-herr.pdf), Lemma 3.3. Rescale z=p u to see both the two lost target digits and the factor p^4 for one final free source digit. At r=1 count the indicated critical roots directly.

**S divisible by p.** The only possible critical class is all y_i=0 mod p. Indeed for a nonzero common magnitude, the sum would be a times one of ±1,±3,±5. For r≥3 this class contributes **zero** unless p³|V, and otherwise contributes
```
p^8 N_(r−3)(S/p,V/p³).
```
For r=1,2 the contribution is p^(4(r−1)) if p^r|V, otherwise zero. The factor p^8 comes from two final free digits in the four independent y_i/p after taking out the cubic scale. There is no quadratic approximation at this class.

For completeness the rank-four recursion is similarly elementary. Write q_1,ε(t)=p³−εp for p∤t, and q_1,ε(0)=p³+ε(p²−p), by the standard finite-field quadratic form count (or four Gauss sums). For r≥2 add the smooth contribution `(q_1,ε(t mod p)−1_{p|t})p^(3(r−1))` to `1_{p²|t} p^4 Q_(r−2),ε(t/p²)`. These formulas give the full prime-power profile without enumerating dimension four at high precision.

## Density and its sharp slow case

A_r converges uniformly in (S,V)∈Z_p² for each fixed p>5, with error O_p(p^−floor(r/3)). In normalized units each singular descent contributes weight p^−2 per two digits in the quadratic recursion, and p^−1 per three digits in the cubic recursion. The cubic descent chain has at most one continuing branch and can end at a unit-S Morse split only once; at most 16 quadratic branches enter at that point. Smooth terms stop, all normalized terminal terms are bounded in terms of p by geometric summation, and the remaining tail after at least r−2 digits is at most a constant times p^−floor(r/3). The limit α_p is positive by the smooth chart above. In particular it is Hölder of exponent 1/3 in the joint p-adic variables, since each A_r depends only on their residues mod p^r.

At S=V=0 the projective section at infinity is the Clebsch diagonal cubic surface. Its point count, and the worst convergence rate, follow directly from the same two-pair chart. For d,e≠0, B_0(d,e)=0 iff d+e=0 or (e/d)²+3(e/d)+1=0. For each exceptional ratio χ(−de)=1: for the quadratic roots use (1+e/d)²=−e/d. The number of exceptional ratios is 2+χ(5). Thus the d,e≠0 contribution is p(p−1)²+p(p−1)(2+χ(5)), using cancellation of χ(−de) over nonzero d,e. If exactly one pair sum is zero there are 2p solutions per nonzero sum, and if both are zero there are p². Consequently
```
(N_1(0,0)−1)/(p−1) = p²+(6+χ(5))p+1,
α_p(0,0) = 1+(6+χ(5))/p+1/p²,
A_(3k)(0,0)−α_p(0,0) = p^−k (1−α_p(0,0)).
```
The last identity follows by unrolling the exact three-digit recurrence, and proves the exponent 1/3 cannot be improved uniformly, even along one fixed target.

For fixed integers S,V with j²V≠S³ for each j=1,3,5, the product of α_p over p>5 converges absolutely to a positive number. Away from the finite primes dividing those differences, the projective closure with Σy_i=S w and Σy_i³=V w³ is a smooth cubic threefold. At infinity the cubic surface is smooth: a projective critical point there would have all coordinates ±a and their odd signed sum zero, which is impossible for p>5. At finite points the only possible obstructions were listed above. The smooth threefold contributes p³+p²+p+1+O(p^(3/2)) by [Deligne's bounds](https://www.numdam.org/item/PMIHES_1974__43__273_0/) and weak Lefschetz; subtracting the surface gives p³+O(p^(3/2)). At these primes there are no singular lifts. This product claim concerns local factors, not a quinary circle-method asymptotic. In contrast the product on the exact cubic cone diverges by the displayed formula.

## Replay and next question

This integer replay (two pair tables, then one lookup) gives independent root counts on representative smooth, quadratic and cubic branches:
```js
const scalar=function scalar(q,S,V){
 const c=Array.from({length:q},(_,i)=>(i*i%q)*i%q);
 const w=Array.from({length:q},()=>new Uint32Array(q));
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)w[(x+y)%q][(c[x]+c[y])%q]++;
 let out=0;
 for(let u=0;u<q;u++)for(let v=0;v<q;v++){
   const L=w[u],R=w[v],s=(V-c[(S-u-v+2*q)%q]+q)%q;
   for(let i=0;i<q;i++)out+=L[i]*R[(s-i+q)%q];
 }
 return out;
};
for(const [q,S,V,expected] of [
 [7,1,1,525], [7,0,0,511], [49,1,1,200655], [49,1,8,176645],
 [49,0,0,177331], [49,0,7,174930], [343,0,0,65765791],
 [343,1,1,69833085], [343,1,50,68656595], [343,1,8,60589235],
 [121,11,0,2663331]
]) if(scalar(q,S,V)!==expected)throw Error([q,S,V]);
```

The seminar's shared-tag work suggested tracking exceptional lifts by their actual critical-output tag rather than overcounting a whole prime level, but no covering theorem is used. The next task is to relate the positive local mass to tuples inside the nonnegative real shell with prescribed index total. The uniform modular result alone supplies no such distribution, and Pollock remains open.
