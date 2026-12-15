# Better periodic Gilbreath bounds when a straight stride fits

In the mixed q-periodic, flat-nonzero first-fold chart, write t for the number of nonzero input residues before the first zero and n=q−1−floor(t/q) for the width of the zero-block index interval. With C the sum of the period signs, let D be the positive least absolute representative of (2C)^−1 mod q. This is the only possible magnitude of a straight increment. The [projective direction bound](https://github.com/eliottcassidy2000/math/blob/b45e19d4d3587cbaeac501eff0cac04d48dcbd5e/research/gilbreath-periodic-phase-projective-turn-bound.md) gives q≤3n²+O(n) without restricting D; the [fixed-drift primitive hexagon](https://github.com/eliottcassidy2000/math/blob/7b2682a1b06afb52f0fa875472277e6e58ea10b9/research/ramanujan_gilbreath_periodic_fixed_drift_primitive_hexagon.md) sharpens the small-D part. The missing intermediate case is handled by rational contraction of integer directions:

```
2 ≤ D ≤ n:  q ≤ (173/72)n² + O(n), uniformly in D.
1 ≤ D ≤ n:  q ≤ (3/2 + 9/π²)n² + O(n log n).
```
In the first range this gives a saving coefficient √(72/173) on q^(3/2), approximately 0.645. **The turn-only range D>n is not covered.** In the exact q=23 residue search that range contains the longest packet, so it cannot simply be omitted.

## A contraction stays valid even when the hexagon misses the origin

As in the projective turn proof put s=−σ/(2C). Reflect (a,b,s) all at once if necessary so that s=D; it pins the same phase. A turn direction is now the projective direction of (u,v)=(D−a,D−b). These points lie in the translated integer hexagon
```
P_D = { (u,v): |u−D|≤n, |v−D|≤n, |u+v−2D|≤n }.
```
For D≤n both coordinate intervals contain zero. Put H=u+v−2D. A point in P_D with H≥0 stays in P_D under contraction by 1/2: the lower sum bound for the contracted point is guaranteed by u+v≥2D and D≤n. A point with H≥−n/2 stays under contraction by 2/3: its sum before contraction is ≥2D−n/2, and (2/3)(2D−n/2)≥2D−n. All upper bounds are preserved too. This works at D=n, where taking an arbitrary primitive representative need not stay in the polygon.

Discard two classes of candidate vectors: those in 2Z² with H≥0, and those in 3Z² with H≥−n/2. Their contracted representatives are integral in P_D and have the same field direction (q>3); excluding the diagonal preserves the turn condition. Removing both classes at once is safe: every discarded vector has a smaller-norm replacement, so repeated descent ends at a surviving representative of the same phase. The counts, to O(n), come from the areas of the indicated planar pieces in the unit hexagon:
```
overall hexagon                 3 n²
half H≥0                        3n²/2
piece H≥−n/2                    19n²/8
discarded union                 3n²/8 + 19n²/72 − n²/24 = 43n²/72
```
The overlap uses 6Z² and the smaller half. The error is O(n) uniformly because the shapes have fixed edge directions, perimeter O(n), and the sublattice indices are fixed. Thus there are at most (173/72)n²+O(n) turns for all D≤n.

For D≥n/20 the straight-run debit (3n²+5n)/(2D) from the projective turn proof is O(n), which gives the first assertion there. For 2≤D<n/20, the origin lies inside P_D. The primitive integer representative stays in P_D and its two signs lie in the centered hexagon of width n+2D. In that symmetric larger hexagon discard points divisible in both coordinates by 2 or 3 and identify opposite signs. Inclusion–exclusion gives at most (n+2D)²+O(n) directions. The straight debit adds at most (3/4)n²+O(n), so this range has coefficient at most 1.96, below 173/72. At D=1 the exact primitive density gives the cited bound 9/π²+3/2. In all cases there are at least q−5 legal triples. Finally t<q(q−n) converts the width bound into the prime-packet saving.

## A separate majority check

If D≤n and r of the signs are plus, then 4Dr = jq±1 for an integer j, because C=2r−q. The integer j cannot equal 2D: the left-hand difference from 2Dq is a nonzero multiple of 2D. Thus the more common sign occurs at least (1/2+1/(4D))q−1/(4D) times. For one fixed sign the number of turns is at most 3n²+2n+1. All its straight runs have the same stride direction; the one-sign entrance bound gives at most (3n²+n)/(2D)+2n/D straight triples of that sign. Removing at most five illegal triples gives q≤6n²+6n+12. This is weaker than projective contraction, but explicitly shows why sign balancing and the inverse stride cannot be chosen independently. It is a separate check on a candidate template, not an independence model.

## Exact ceilings restricted to D≤n

Use the circular search from the [exact residue ceilings](https://github.com/eliottcassidy2000/math/blob/02b3a89f49ebda32e597b2949908087a223270c6/research/nemenyi_gilbreath_mixed_periodic_sign_one_third_and_q23_ceilings.md). In a gap of length G between zeros, every smaller prefix length t≤G−1 can be obtained by starting later and rotating the sign word. The extra restriction D≤n is exactly t≤q(q−D)−1. Thus this gap contributes at most min(G−3,q(q−D)−3) signs. The resulting exact ceilings are:

| q | General mixed ceiling | Ceiling when D≤n |
|---:|---:|---:|
| 3 | 5 | 3 |
| 5 | 16 | 14 |
| 7 | 33 | 32 |
| 11 | 80 | 74 |
| 13 | 110 | 110 |
| 17 | 185 | 185 |
| 19 | 222 | 222 |
| 23 | 326 | 319 |

The finite best q=23 template has D=9 and n=8 at its longest start. The proof target left open by this comparison is precisely how turns can be ordered when the straight stride is too large to occur. These are modular ceilings conditional on the sign template, not prime occurrence results or bounds on the leading-one wall.

```js
function bestPeriodic(q){
 const split=q>>1, lmax=1<<split, hmax=1<<(q-split);
 const A=new Uint8Array(lmax),B=new Uint8Array(hmax),
       CA=new Uint8Array(lmax),CB=new Uint8Array(hmax);
 for(let i=1;i<lmax;i++){const b=i&-i,j=31-Math.clz32(b);A[i]=(A[i^b]+q-1-j)%q;CA[i]=CA[i^b]+1;}
 for(let i=1;i<hmax;i++){const b=i&-i,j=31-Math.clz32(b);B[i]=(B[i^b]+q-1-j-split)%q;CB[i]=CB[i^b]+1;}
 const mod=x=>((x%q)+q)%q, inv=new Uint8Array(q);
 for(let i=1;i<q;i++)for(let j=1;j<q;j++)if(i*j%q===1){inv[i]=j;break;}
 const bval=new Int16Array(q),mult=new Uint8Array(q),low=new Uint8Array(q),high=new Uint8Array(q);
 let masks=0,best=0,arg=null,ties=0,typ=0,active=0,activeArg=null;
 for(let HH=0;HH<hmax;HH++)for(let LL=0;LL<lmax;LL++){
  const count=CA[LL]+CB[HH];
  if(!count||count>q>>1||((A[LL]+B[HH])%q))continue;
  const w=HH*lmax+LL,C=mod(2*count), cinv=inv[C],d=inv[mod(2*C)],D=Math.min(d,q-d);masks++;
  let y=0,v=0,top=0;
  for(let j=0;j<q;j++){bval[j]=mod(y);y+=v;v+=((w>>j)&1)?1:-1;mult[j]=mod(-cinv*inv[j]);}
  if(mod(y))throw Error("wrong rotation");
  for(let x=1;x<q;x++){
   low.fill(q);high.fill(0);
   for(let j=1;j<q;j++){
    const k=(mult[j]*(x+bval[j]))%q;
    if(low[k]===q)low[k]=j;high[k]=j;
   }
   let prev=-1,first=-1;
   function take(a,b){const gap=b-a;if(gap>top)top=gap;const bounded=Math.min(gap-3,q*(q-D)-3);if(bounded>active){active=bounded;activeArg={w,x,a,b,D};}
    if(gap>best){best=gap;arg={w,x,a,b};ties=0;typ=0;}
    if(gap===best)ties++;
   }
   for(let k=0;k<q;k++)if(low[k]!==q){
    let curr=k*q+low[k];
    if(first<0)first=curr;else take(prev,curr);
    prev=k*q+high[k];
   }
   take(prev,first+q*q);
  }
  if(top===best)typ++;
 }
 if(masks!==(2**q-2)/(2*q))throw Error([q,masks]);
 return {q,masks,bestSigns:best-3,zeroGap:best,arg,ties,typ,active,activeArg};
}
const values=[3,5,7,11,13,17,19,23].map(bestPeriodic);
if(values.map(x=>x.active).join()!=="3,14,32,74,110,185,222,319")
 throw Error("straight-stride ceilings");
```
