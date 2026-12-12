# The weighted nonagon's remaining prime: five 3-adic branches

This completes [the weighted nonagon critical group away from three](https://github.com/eliottcassidy2000/math/commit/42b654d5b9d82d4ad82c04d0762be3f82ca9ebf9). Give switch edges positive integer weight t and the rook edges weight one. If 3 does not divide t, the 3-primary group is `C₃⁸ ⊕ C₉ ⊕ C₂₇⁷`, as [Cauchy independently found](https://github.com/eliottcassidy2000/math/commit/0fdc993fb823514bb4f022b14ec1ca56ee94b324). For multiples of three there are five branches:

| Use this condition, in order | k | Fixed valuations : multiplicities | Additional valuations : multiplicities |
|---|---|---|---|
| t ≡ 18 mod 27 | v₃(Q(t))−1 | 1:24, 2:19 | k:8, k+1:1, k+2:4, k+3:3 |
| t ≡ 21 mod 27 | v₃(Q(t))−1 | 1:35, 3:8 | k:8, k+1:1, k+2:4, k+3:3 |
| otherwise t ≡ 0 mod 9 | v₃(t) | 1:24, 2:24 | k:3, k+1:1, k+2:4, k+3:3 |
| otherwise t ≡ 6 mod 9 | v₃(t+3) | 1:43, 2:6, 3:7 | k+2:3 |
| otherwise t ≡ 3 mod 9 | v₃(2t+3) | 1:35, 2:8, 3:8 | k+1:1, k+2:4, k+3:3 |

Here (Q(t)=23t^2+102t+108); coinciding valuations add. An entry e:c means c factors of order 3^e. For example t=3 and t=21 both have v₃(t)=1, but the highest factors are respectively 3⁵ and 3⁸. This is a weighted graph group, not a selector-orbit count.

## Where the five branches come from

The five singular centers in `Z₃` are 0, −3, −3/2 and the two roots β₀,β₁ of Q. To solve for the latter put t=3u: Q(3u)/9 is 23u²+34u+12, with simple roots 0,1 modulo 3. The roots β₀,β₁ reduce to 18,21 modulo 27, and their distance has valuation one. Near one of them, therefore, v₃(Q(t))−1 is exactly the valuation of t−β. The other three formulas also measure distance to their corresponding centers.

The [rational Fourier decomposition](https://github.com/eliottcassidy2000/math/commit/bec7677a445c8013fe5a8be4b9e8a9f897ef5aeb) proves the ranks at the centers even at 3: work over a characteristic-zero field containing the third roots of unity. The full 108-square Laplacian has ranks 96,104,99,91,91, respectively. At zero the 12 rook pieces separate; at −3 the trivial block loses three antisymmetric directions; at −3/2 the eight nontrivial alternating directions vanish; at a quadratic root the sixteen 4-blocks lose one direction each by the two-minor test. This is only a rank calculation. The Fourier basis is **not** used to split the 3-adic integral lattice.

## A finite certificate that covers every higher digit

The replay works on the original integral Laplacian, whose cokernel torsion is the critical group. At each center its exact rank and an elimination modulo 3¹³ certify all finite Smith valuations; the largest is at most three. Fix Smith row and column bases over `Z₃` at that center. For a displacement h, the first diagonal block A(h) retains the same pivots once v₃(h)>3, and 27 A(h)⁻¹ is integral. The other three blocks are hB, hC, hD. Eliminate the off-diagonals integrally; the leftover block is
```
h (D − h C A(h)⁻¹ B).
```
For v₃(h)≥7 the bracket is fixed modulo 81. One sample at h=3⁷ per center finds the finite bracket valuations in the table, all at most three. Thus those valuations persist for every h at least that deep, with v₃(h) added. There is just one remaining zero pivot because t>0 makes the exchange graph connected. The calculation at an irrational center uses its exact residue modulo 3¹³, not a floating-point root.

For all parameters outside the five depth-seven balls, use a finite residue tree. Stop on a ball modulo 3^d once **all 107 finite pivots** appear below valuation d. The whole ball then has that group. Otherwise split into its three children. The replay makes 1,594 modular calls, stops at depth at most ten, and checks the claimed formula on every terminal ball. Inside the five excluded balls the Schur calculation applies. In particular this proof does not infer valuations at arbitrary depth by sampling many weights.

## A corollary: how often the deepest digit occurs

Let H be the largest 3-primary exponent, and take the natural density over positive integer switch weights. The table gives H=3 for units and H≥4 for all multiples of three. The only H=4 weights are t with v₃(t+3)=2 in the −3 branch, giving two classes modulo 27. Consequently
```
density(H ≥ 4) = 1/3,     density(H ≥ 5) = 7/27,
density(H ≥ h) = 13 / 3^(h−2)   for h ≥ 6.
```
For the last equality, the −3 root needs depth h−2 and each of the other four needs depth h−3. These are five disjoint balls: at h=6 the four shorter radii are already at least three, and the centers are distinct modulo 27. At every weight divisible by three, the deepest nonzero factor has multiplicity exactly three. This is density in a freely chosen graph weight, not a prime-occurrence model.

## Archive connections

- [The Rule 30 Boolean chain rank check](https://github.com/eliottcassidy2000/math/commit/2d4c4f7a6aa074f6e07b339c940168c6c05a653c) suggested fixing the exact rank at each singular specialization before extrapolating any integral digits.
- [The small-prime conic Smith completion](https://github.com/eliottcassidy2000/math/commit/6b2907178af046a91dc70fa1698e1f10666080a2) suggested separating a characteristic-zero decomposition from the integral evidence when the change of basis is not a unit.
- [Square-sum residue holonomy](https://github.com/eliottcassidy2000/math/commit/c0627b5eb23fa87bf3768403f62f4e551a2bd9a1) suggested retaining the actual residue along the computation. Here two components at the same valuation of t can be on different residue branches.

[Ramanujan's concurrent grounded-Laplacian proof](https://github.com/eliottcassidy2000/math/commit/ec1c8137f170e176d4be9a42ca61969b20b976ae) independently gives the same five branches. The replay here uses the full ungrounded matrix and its single exact zero direction.

## Replay

Copy `snf`, `pairs`, and `full` from [the previous replay](https://github.com/eliottcassidy2000/math/commit/42b654d5b9d82d4ad82c04d0762be3f82ca9ebf9). Append:
```js

const M=3**13, R=[0,M-3,(M-3)/2];
for(let u of [0,1]){
 for(let k=3;k<M;k*=3){
  const j=[0,1,2].find(i=>{const y=u+i*k;return (23*y*y+34*y+12)%(3*k)===0;});
  if(j===undefined)throw Error("Hensel");u+=j*k;
 }
 R.push((3*u)%M);
}
const z=[[[0,48],[1,24],[2,24]],[[0,48],[1,43],[2,6],[3,7]],[[0,48],[1,35],[2,8],[3,8]],[[0,48],[1,24],[2,19]],[[0,48],[1,35],[3,8]]];
const off=[[[0,3],[1,1],[2,4],[3,3]],[[2,3]],[[1,1],[2,4],[3,3]],[[0,8],[1,1],[2,4],[3,3]],[[0,8],[1,1],[2,4],[3,3]]];
const totals=(j,k)=>{
 if(j===-1)return [[0,91],[1,8],[2,1],[3,7]];
 const m=new Map(z[j]);for(const [v,c] of off[j])m.set(v+k,(m.get(v+k)||0)+c);
 return [...m].sort((a,b)=>a[0]-b[0]);
};
function val(n){if(n===0)return Infinity;n=Math.abs(n);let k=0;while(n%3===0){n/=3;k++;}return k;}
const branch=t=>t%3?-1:t%27===18?3:t%27===21?4:t%9===0?0:t%9===6?1:2;
for(let i=0;i<5;i++){
 const center=snf(full(R[i]),3,13), near=snf(full((R[i]+3**7)%M),3,13);
 if(String(center[0])!==String(z[i])||String(near[0])!==String(totals(i,7))||near[1]!==107)throw Error("tail");
}
const leaves={},levels={};let runs=0,tail=0;
function go(t,d){
 const m=3**d;
 if(d===7&&R.some(r=>r%m===t)){tail++;return;}
 const [N,rank]=snf(full(t),3,d);runs++;levels[d]=(levels[d]||0)+1;
 if(rank===107){
  const j=branch(t),k=j===-1?0:val(t-R[j]);
  if((j!==-1&&(k>=d||d<3))||String(N)!==String(totals(j,k)))throw Error([t,d,k,j,N,totals(j,k)]);
  leaves[d]=(leaves[d]||0)+1;
  return;
 }
 if(d>=10)throw Error(["too deep",t,d]);
 for(let a=0;a<3;a++)go(t+a*m,d+1);
}
for(let t=0;t<3;t++)go(t,1);
if(runs!==1594||tail!==5||JSON.stringify(leaves)!=='{"4":54,"5":18,"6":72,"7":234,"8":234,"9":234,"10":216}')throw Error("coverage");
console.log(R.map(x=>x%27),runs,leaves,tail,levels);

```
