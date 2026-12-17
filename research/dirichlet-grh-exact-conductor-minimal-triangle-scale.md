# The least integer scale for an exact-conductor triangle deficit

The [conductor slices](https://github.com/eliottcassidy2000/abstract-structures/blob/84f7c6ea3e78455032db05886ef80a7fff39b896/research/grh-exact-conductor-energy-unweighted-tournament-slices.md) clear a denominator on the projected tape and then square. The [primitive port cycles](https://github.com/eliottcassidy2000/math/blob/60f6dbdf06addc2600905e2f5fdb4c3d2341d54e/research/dirichlet-grh-primitive-port-cycles-and-erasure-threshold.md) provide an alternate factorization into alternating boxes. The [opposite-score switch](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md) compiles squares. The [optimal signed event lift](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) compiles triangular numbers. Together they give two sharp, **different** integer scales.

## The quadratic form, and its exact integer denominators

Let c>1 divide Q. Set m=φ(Q)/φ(c), and for p|c let k_p=|ker(U(c)→U(c/p))| (U denotes units). If some k_p=1, there is no primitive sector. Otherwise set D_c=∏k_p, D=mD_c and A=∏(k_p−1). Sum the integer input tape f down from U(Q) to d on U(c), with the aligned unit-fiber convention. If P projects onto exact conductor c at level Q and E=||Pf||², then E=||P_c d||²/m. In each H-coset at level c, D_c P_c is the tensor product of k_p I−J. Thus D E is a direct sum of these integer quadratic forms, one per coset, on d.

Across all integer tapes, the least positive integral scale N making NE integral is
`N = D / gcd(D,A,2)`.
Every diagonal entry of D_c P_c equals A. Every off-diagonal term contributes twice its matrix entry. There is an off-diagonal entry ±1: take opposite corners differing on all axes of a single grid. Hence the gcd of all values of D E is gcd(A,2), by testing a single coordinate and polarizing on an opposite pair. Every integer d is an allowable sum-down tape (choose one lift per residue), so the same denominator is sharp upstairs. In contrast, the least positive integral scale admitting a sum of squares of **fixed integer linear reads** is D. For such a representation the Gram on d must be integral; its opposite-corner entry is ±N/D, forcing D|N. This lower bound does not apply to arbitrary nonlinear encodings of the final scalar.

## The alternating-box compilation achieves both costs

The elementary local identity is `k I−J=Σ_(a<b)(e_a−e_b)(e_a−e_b)^T`. Tensor it over all p. For each product of unordered pairs, let s_B be the alternating signed sum of the input on its corners. Then
`D E = Σ_B s_B²`.
The [ordinary opposite-score switch](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md) applies directly to the vector of box reads; no squared projection denominator. Within the still narrower class of rank-one positive terms supported on minimum-size pure packets, every box must occur: the clean support proof forces each minimum packet to be an alternating box, and its fully opposite pair of corners occurs in no other box. That entry determines the total weight of this box to be exactly one in the normalized expression.

If the sharp integer scale is D/2, A is even and some k_p is odd. Orient comparisons in one such axis by a regular cyclic tournament on its k_p levels; orient the other pairs arbitrarily but consistently in each coset. The signed sum of the pair-difference vectors on that axis is zero, because its in- and outdegrees agree. As a result Σ_B s_B=0, and
`(D/2) E = Σ_B s_B(s_B−1)/2`.
Each summand is the triangular deficit of the signed-event construction with nonnegative excursion t_B=s_B−1 if s_B≥1 and −s_B otherwise; indeed t_B(t_B+1)=s_B(s_B−1). Realize each by t_B outward unit events. Pad all blocks to a common odd size using center-preserving two-tip moves from the same construction. Place the blocks over a regular outer tournament, adding a dummy regular block if the number of blocks is even. Compared to equal-size regular blocks in the same outer tournament, the directed-triangle deficits add: a triple from three blocks depends only on the outer tournament, a triple from exactly two blocks is never cyclic, and the regular comparison is itself regular. This gives **one ordinary tournament at the least integer scale**, with no marked readout. It does not assert smaller vertex order: the sharper normalization may cost more blocks. Nor does it claim nesting as Q or the tape changes.

For Q=c=45, one has k_p=3,4, D=12 and A=6. Clearing the original φ(45)=24 on the vector before squaring uses scale 576; the fixed linear square construction uses 12, and the balanced triangular construction uses **6**, which is best possible with universal integer output.

## Related tests, not arithmetic consequences

- The [conjugate-pair weak-signal control](https://github.com/eliottcassidy2000/math/blob/75608c5c611af8ef0292353992145c4735dd8e25/research/weil-grh-registered-port-sparse-negative-witness.md) localizes a vector by cancellation on one χ² fiber. Although a clean read can therefore use fewer ports, one arbitrary erasure requires the whole fixed port bank in the arbitrarily weak regime: surviving every one-coordinate deletion requires a two-dimensional supported subspace, and the full pair contains a character nonzero everywhere.
- The [near-dyadic Gilbreath parity board](https://github.com/eliottcassidy2000/math/blob/2a8cbcbfca6c5625f98f87b341e01b833e176ca6/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md) also compiles a register into a deficit. Here the box addresses are cuts of an unordered residue tape. There the ordered prime-index lags are input. Transporting the compiler does not transport a bound on the register values.
- To test an averaged variant of the existing split-prime tower, write E_q(x) for its split-class prime-count discrepancy. If `∫_2^X E_q(x)² dx/x = O_{q,ε}(X^(1+ε))` for every ε>0, the discrepancy's Mellin integral converges absolutely for Re s>1/2: sum the Cauchy–Schwarz bound over dyadic intervals, choosing ε<2 Re s−1. For Re s>1, partial integration of prime counts gives the partial prime series, and differentiation gives the corresponding log-weighted prime series. Terms of prime-power exponent at least two converge absolutely there and extend holomorphically to Re s>1/2. The reference Li term contributes the original pole at s=1 to the log-weighted series. The identity-class same-sign residue argument then rules out off-line zeros exactly as in the split-prime tower. Conversely, the classical GRH pointwise bound implies this averaged bound. Using the triangle deficit instead of E_q² gives the same criterion (the discrepancy is integral if using the rounded reference, and replacing rounding makes only a bounded additive error in the discrepancy). This is an equivalence, not a proof of the averaged estimate.

## Replay

382 (Q,c) pairs with 2≤c|Q≤100 compare the original Möbius-averaged tape, the box energy, and, when an odd axis exists, the signed cancellation and half-energy identity. Examples with empty primitive block are included.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function pps(n){let out=[];for(let p=2;p<=n;p++)if(n%p===0){let pp=1;while(n%p===0){n/=p;pp*=p;}out.push([p,pp]);}return out;}
function units(n){return Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1);}
function replay(Q,c){const U=units(Q),C=units(c),m=U.length/C.length,f=Array.from({length:U.length},(_,i)=>(91*i+19*i*i+Q)%59-29),d=C.map(x=>U.reduce((s,y,i)=>s+(y%c===x?f[i]:0),0)),pp=pps(c),ks=pp.map(([p,b])=>p===b?p-1:p),D=ks.reduce((s,k)=>s*k,m);
let y=f.map((_,i)=>{let z=0;for(let s=0;s<1<<pp.length;s++){let b=c,sign=1;pp.forEach(([p],j)=>{if(s>>j&1){b/=p;sign=-sign;}});let a=0,k=0;U.forEach((v,j)=>{if(v%b===U[i]%b){a+=f[j];k++;}});if(D%k)throw Error("scale");z+=sign*a*(D/k);}return z;});
let out=0, box=0, signed=0, tri=0;for(let i=0;i<f.length;i++)out+=f[i]*y[i];
const cosets=Object.groupBy(C,x=>pp.map(([p,b])=>x%(b/p)).join(":"));
for(const Z of Object.values(cosets)){const Y=pp.map(([p,b])=>[...new Set(Z.map(x=>x%b))]);let byKey=new Map(Z.map(x=>[pp.map(([p,b])=>x%b).join(":"),d[C.indexOf(x)]]));const pairs=Y.map(y=>y.flatMap((x,i)=>y.slice(i+1).map((v,j)=>y.length%2&&j+1>(y.length-1)/2?[v,x]:[x,v])));const B=pairs.reduce((s,y)=>s.flatMap(x=>y.map(z=>[...x,z])),[[]]);for(const b of B){let t=0;for(let s=0;s<1<<b.length;s++){let sign=1,coord=b.map((v,i)=>{let k=s>>i&1;if(k)sign=-sign;return v[k];});t+=sign*byKey.get(coord.join(":"));}box+=t*t;signed+=t;tri+=t*(t-1)/2;}}
if(ks.some(k=>k%2===1)&&(signed!==0||2*tri!==box))throw Error("balanced sidecar");
if(out!==box||y.reduce((s,v)=>s+v*v,0)!==D*box)throw Error([Q,c,out,box]);
return box;}
let checks=0;for(let Q=2;Q<=100;Q++)for(let c=2;c<=Q;c++)if(Q%c===0){replay(Q,c);checks++;}
console.log({checks});
```
