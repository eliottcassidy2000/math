# Two reflection-symmetric binary tracks recover the Selfridge cover clock

## Result

For a ring of width N = 2^s 3^a with a ≥ 1 and s ≥ 1, no scalar reflection-symmetric, translation-invariant linear binary cellular automaton, of any radius, has an eventual orbit period divisible by 3. Two binary tracks suffice at radius one, without an external dynamic clock. At N=36 they recover all seven **named** Selfridge divisor tests for 78557 at every step. This improves the prior comparison with width-36 Rule 90, not the bound on the least Sierpiński number.

Start from the [marked phase atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fermat-bott-clock), the [Rule 90 width-36 note](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/sierpinski_78557_rule90_width36_clock_20261213.md) and the [full period-36 cover classification](https://github.com/eliottcassidy2000/each-problem/blob/main/sierpinski-78557/full-period-36-cover-classification.md). The earlier note needs an independent nine-state clock if the update stays exactly Rule 90. Here the update changes, but remains local, linear and reflection symmetric.

## No one-track symmetric linear solution

Work in R = F₂[x,x⁻¹]/(x^N−1). A scalar symmetric rule multiplies by f with f(x)=f(x⁻¹) in R. If ζ has order 3^j, j≥1, then 2^(3^(j−1)) ≡ −1 mod 3^j. Indeed v₃(2^(3^(j−1))+1)=j by lifting the exponent (or repeated factorization of a cube plus one). Thus f(ζ) is fixed by the 3^(j−1)-st iterate of the binary Frobenius and belongs to F_(2^(3^(j−1))). Its nonzero order divides 2^(3^(j−1))−1, which is not a multiple of 3. At ζ=1, the nonzero value is 1. The repeated-root thickening only contributes a power of two to the order on each unit component: its principal units have 2-power order by Frobenius. The other components are nilpotent and disappear from any eventual orbit. This proves the obstruction for every seed. In fact the odd part divides 2^(3^(a−1))−1.

## Two tracks, two reflected outputs

Let H=x+x⁻¹ and update (u,v) ↦ (Hu+v,u), with initial state (1,0). This update is reversible, with inverse (u,v) ↦ (v,u+Hv). There are two local readings
`D_+ = u+x⁻¹v` and `D_- = u+xv`.
Under the update they multiply by x and x⁻¹ respectively. Spatial reflection swaps these readings but commutes with the update. Consequently they start together and follow x^t and x^(−t) at step t. A fixed coordinate labeling at width 36 identifies t mod 36 from D_+, and the seven divisor tests are the indicated congruences:

    (prime, order, residue)
    (3,2,0), (5,4,1), (7,3,1), (13,12,11),
    (19,18,15), (37,36,27), (73,9,3).

No moving external clock is used. The labels are static, and the construction covers only the known certificate. The 37-test alone already forces a multiple of 36 as an eventual output period.

The actual two-track orbit has least period N when N is even and 2N when N is odd. For the upper bound, the first component at time t is Σ_{j=0}^t x^(t−2j), and the second is the preceding row (zero before the start). At even N, the N terms at t=N−1 visit each position of their parity twice, so this row vanishes, and t=N leaves only 1. At odd N, the row at N−1 is the nonzero all-ones vector, so N is not a return; at 2N−1 the positions each occur twice, and the next row is again 1. The moving readings force any return time to be divisible by N. The two-track formula also gives the exact order of the update on all states: the other module basis vector is the inverse image of the first.

## The gluing is not a change of basis

The map to the two directional readings has image exactly the pairs (d_+,d_−) with d_++d_− ∈ HR, because solving Hv=d_++d_− is the only condition. Its kernel and cokernel have binary dimension deg gcd(x²+1,x^N−1). This is two at even N and one at odd N. At even N the two checks are the XORs of d_++d_− on the even and odd positions separately; at odd N there is only total XOR. So the two waves are a quotient, not a decomposition of the entire intrinsic two-track state into independent waves. In particular both marked phases agree on the state at t and t+N for odd N, even though the true states differ. This is an explicit correction to inferring invertibility from two clean local descriptions.

## Reading crosswalk

- [The Angry Bird, §§4–7](https://hexagonmath.org/pdf/2612.03566v1) supplies the methodological cue: retain the edges and root-of-unity weights of a tree-of-triangles calculation, then prove what the state sum sees. Here the exact retain/forget test is elementary binary linear algebra; it does not extend the paper's skein relations or prove its categorical claims.
- [Bimonster, §1](https://hexagonmath.org/pdf/2612.02866v1) is the likely link from the Dynkin discussion. It proposes ascent via **marked** mirror strata, with restrictions checked at each stage. Analogous test for the present construction: the two projected cycles do not determine the full state (explicit kernel above); this is not a claim about Allcock's orbifold groups.
- [Monotone Lagrangians and mirror fibres, v2 abstract](https://hexagonmath.org/2612.04183v2) reports a family transform that keeps determinant holonomies under chart restriction. Our distinct finite counterpart is to keep the directional map and write down its exact kernel, rather than infer an equivalence from chart agreement.
- [Helson zeta functions, §§3.2–4](https://hexagonmath.org/pdf/2612.04686v1) preserves specified moments when redistributing a measure onto primes, then tracks which local variations are available. That is not a theorem about consecutive prime gaps. Here the two parity checks give a precise example of which global moment conditions actually remain after local projection.
- [Graph-Linear, parity anchors](https://github.com/xuda-ye-math/Graph-Linear/blob/main/Paper/sections/06-anchors.tex) accounts for the parity conditions left after degree splitting by retaining a hidden tree of fair edges. A direct finite comparison is that H sends the basis vector at i to the two incidences at i−1 and i+1; these span exactly the XOR-zero subspace on each component of the step-two graph. Thus the gluing constraints above are precisely component parities, not independence of the two waves. The source works with independent undirected edge sampling; it does not give a canonization bound for structured tournament tilings.
- [Factoring Integer Polynomials, projection step](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/main/Paper/sections/03-projection.tex) uses logarithmic derivatives and sends the test functional down the factor tree by multiplication with the sibling product. It separates what a compressed reading can certify from the local factors it does not recover individually. Our two-track projection has exact constant-size global loss instead; no claim about factoring integers.
- [Spherical seven-design working paper](https://airr.science/papers/ARR-2026-6MTXX8RVF581WV7R/versions/v1/) reports a rank-20 complex projection with a three-point determinant test, then an almost-antipodal pair bound at 23 nodes. The reusable move is checking a coupled pair rather than adding single-site bounds. The two-wave parity criterion is a proved toy instance of this move, not a new design bound. The archive identifies this version as a working paper, not peer review.

## Replay

The following checks the periods at widths 1 through 256, both signed readings at every simulated step, and all seven named divisibilities at width 36.

```js
function check(N){
 const n=BigInt(N),mask=(1n<<n)-1n;
 const L=a=>((a<<1n)&mask)|(a>>(n-1n));
 const R=a=>(a>>1n)|((a&1n)<<(n-1n));
 const guards=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
 let u=1n,v=0n,f=1n,b=1n,first=0;
 for(let j=0;j<=2*N;j++){
  if((u^L(v))!==b||(u^R(v))!==f)throw Error('rails');
  if(j&&u===1n&&v===0n&&!first)first=j;
  if(N===36){
   const phase=f.toString(2).length-1;
   for(const [p,d,r] of guards)
    if((phase%d===r)!==((78557n*(1n<<BigInt(j))+1n)%BigInt(p)===0n))
     throw Error('guard');
   if(!guards.some(([,d,r])=>phase%d===r))throw Error('not covered');
  }
  [u,v]=[L(u)^R(u)^v,u]; f=L(f); b=R(b);
 }
 if(first!==N*(N%2?2:1))throw Error('period');
}
for(let n=1;n<=256;n++)check(n);
```
