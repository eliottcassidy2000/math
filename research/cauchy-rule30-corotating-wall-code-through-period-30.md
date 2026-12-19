# Seven Rule 30 walls that corotate with their XOR derivative

The [first false endpoint at width 47](https://github.com/eliottcassidy2000/math/blob/e6a7e1cd4d5710b078d03a99e275f44c56d3d895/research/cauchy-rule30-first-false-endpoint-return.md) works because the wall word z=011 satisfies Rz XOR z=R²z. If a wall z with this property first exits as itself, then each continuation is a rotation of the previous first-reset block. The linear phase equation is necessary for *that mechanism*, not for all false endpoint returns or all genuine unchanged seams.

**Exact result:** At primitive temporal periods up to 30 there are seven nonzero phase necklaces satisfying z XOR Rz=Rʲz for some j. Only the period-3 necklace actually returns at the first zero wall. The other six first exits are **not even rotations** of the input. The period-21 pair first hits its zero wall at spatial widths **3,386,697** and **10,845,182**. This complement to [Hardy's spatially bounded all-clock scan](https://github.com/eliottcassidy2000/math/blob/a61c303aba40dd9f60feb73e7d65e00ef22eb60e/research/hardy-rule30-unchanged-seam-functional-overlap-through-46.md) restricts the clocks via an exact linear condition but places no common spatial cutoff on the seven first resets.

## Cyclic kernel

Encode time positions by increasing powers of X in F₂[X]/(Xᴾ+1), so R is multiplication by X⁻¹. The equation becomes (Xʲ+Xʲ⁻¹+1)z=0. Its kernel is exactly the multiples of (Xᴾ+1)/g, where g=gcd(Xᴾ+1,Xʲ+Xʲ⁻¹+1), with multiplier of degree less than deg g. This follows by canceling g in the divisibility condition and using coprimeness. In particular the dimension is deg g. The cases j=0,1 force z=0. For a primitive word, two admissible shifts must be equal modulo P; otherwise their difference is a smaller period. Count or enumerate the kernels, discard shorter-period words, then quotient by phase rotation. This also gives a finite observer for candidate periods without enumerating all 2ᴾ wall words. For instance the period-21 candidates come from the two reciprocal lag polynomials; for one orientation, X⁵+X⁴+1 has irreducible factors of orders 3 and 7. The primitive 21 phase requires both components.

| Temporal period | Shift j | Input bitmask (first bit least significant) | First spatial exit | Exit bitmask |
|---:|---:|---:|---:|---:|
| 3 | 2 | 3 | 11 | 3 |
| 7 | 3 | 29 | 320 | 44 |
| 7 | 5 | 23 | 289 | 55 |
| 15 | 4 | 3929 | 783 | 29440 |
| 15 | 12 | 2479 | 11220 | 7877 |
| 21 | 5 | 128305 | 3386697 | 457873 |
| 21 | 17 | 72031 | 10845182 | 688959 |

## First versus eventual reset

Begin at (0,z), then update (a,b) to (b,R a XOR (a OR b)). Stop the first time the second entry is zero. Independently of the measurements above, such a return to a zero second entry must occur for every finite clock word. When the first entry of the output is a nonzero b, the predecessor is unique: if two predecessor columns differ by e, then Re=e AND NOT b. If e is nonzero, preservation of its Hamming weight by R forces e AND NOT b=e, hence e=Re is a nonzero constant, contradicting b≠0. If an orbit had no zero, any repeated pair could therefore be followed back uniquely until it repeated (0,z), impossible without a zero wall. The finite state count then gives a crude cutoff. The table instead uses the first observed reset, with exact finite replay, and compares its exit phase class directly. This does not identify the physical single-impulse column.

```js
const degree=x=>31-Math.clz32(x);
function divide(a,b){let q=0;const d=degree(b);while(a&&degree(a)>=d){const t=degree(a)-d;q^=1<<t;a^=b<<t;}return [q,a];}
function gcd(a,b){while(b){const r=divide(a,b)[1];a=b;b=r;}return a;}
function periods(P){
 const N=1<<P,mask=N-1,seen=new Set(),rows=[];
 const R=w=>(w>>>1)|((w&1)<<(P-1));
 for(let j=2;j<P;j++){
  const g=gcd(N|1,(1<<j)|(1<<(j-1))|1),h=divide(N|1,g)[0],D=degree(g);
  for(let i=1;i<(1<<D);i++){
   let w=0;for(let r=i,b=0;r;r>>>=1,b++)if(r&1)w^=h<<b;
   if(seen.has(w))continue;
   let u=w,n=0,lo=w;do{seen.add(u);u=R(u);lo=Math.min(lo,u);n++;}while(u!==w);
   if(n!==P)continue;
   rows.push({P,j,w:lo});
  }
 }
 return rows.sort((a,b)=>a.j-b.j||a.w-b.w);
}
function first(P,w,cap){
 let a=0,b=w;
 for(let d=1;d<=cap;d++){const c=((a>>>1)|((a&1)<<(P-1)))^(a|b);a=b;b=c;if(!b)return [d,a];}
 return null;
}
const want=[[3,2,3,11,3],[7,3,29,320,44],[7,5,23,289,55],[15,4,3929,783,29440],[15,12,2479,11220,7877],[21,5,128305,3386697,457873],[21,17,72031,10845182,688959]];
const got=[];
for(let P=1;P<=30;P++)for(const row of periods(P)){
 const f=first(P,row.w,11000000);
 if(!f)throw Error("unfinished wall");
 let a=row.w,rot=false;do{
  rot ||= a===f[1]; a=(a>>>1)|((a&1)<<(P-1));
 }while(a!==row.w);
 if(rot!==(P===3))throw Error("exit class");
 got.push([P,row.j,row.w,...f]);
}
if(JSON.stringify(got)!==JSON.stringify(want))throw Error("census");
```

The linear phase equation is the same shift/XOR algebra used in [Pascal and Gilbreath parity](https://github.com/eliottcassidy2000/math/blob/6bac7dd43361ecc747e99228e55d1b66abe2d8b3/research/shannon-gilbreath-frontier-one-wrong-read-three-checks.md) for finite transfer tests, but the first reset uses integer clock positions and the nonlinear OR, so closure in a linear kernel does not guarantee first-return symmetry. The [guarded Fano chart](https://github.com/eliottcassidy2000/math/blob/c0d47b3f14b2b5a754b8feb4fea4c375edba344b/05-knowledge/results/incidence_attractors_20261028/THEORY.md) gives a separate caution about symmetry before added legality constraints. The [Rule 30 entrance forest](https://github.com/eliottcassidy2000/abstract-structures/blob/86ddad7e2d9278c6538d031e945adf5018f5bde2/abstract-concepts/rule30-antiperiodic-entrance-forest.md) treats actual period-doubling entrances, not this prescribed wall family.
