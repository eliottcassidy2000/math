# Forty entries are necessary to match four reset coefficients on one rational progression

For two distinct equal-size histograms carried by one rational geometric progression, with arbitrary support and skipped powers, the smallest mass per side that matches **four reset coefficients C,J₁,J₂,J₃ is 40**. Up to exchanging the sides and multiplying all widths by a common number, the extremizer has signed counts at successive powers of two
```
[1, −6, 10, 1, −8, −9, 6, 6, −1, 8, 8, 0, −16].
```
The positive and negative masses are both 40. The next coefficient J₄ separates the two histograms. This extends [Cauchy's 18-entry minimum for three coefficients](https://github.com/eliottcassidy2000/math/blob/f6683ac06a0d0a739be2c49feaf5f5102e6217ac/research/cauchy-gilbreath-geometric-reset-collision-with-many-widths.md), using [Euler's bounded carry method](https://github.com/eliottcassidy2000/math/blob/76782a14f9f531205d0f14ca0905ce839d2513ab/research/gilbreath-dyadic-reset-histograms-arbitrary-support.md) with two more Taylor coordinates than the original two-coefficient test.

## Translation to a bounded carry proof

Remove common entries and normalize the smallest occupied exponent to zero. Put P(X)=Σ c_i X^i, the signed difference of the two histograms' count polynomials, for widths D r^i. Equal size is P(1)=0. By the [triangular coefficient-to-moment dictionary](https://github.com/eliottcassidy2000/math/blob/a5a75de1d8f5c02dff20dce533260197db0cb21d/research/gilbreath-finite-prefix-reset-all-log-orders-stieltjes.md), the four reset coefficients agree exactly when the reciprocally weighted log moments of orders 0,1,2,3 agree. Expanding (log D+i log r)^j shows this is equivalent to a root of multiplicity at least four at X=1/r. If r=A/B>1 is reduced, Gauss's lemma makes the leading count divisible by A⁴. Its absolute value is at most the mass. Thus for mass at most 40, A=2 and B=1. There is no separate non-dyadic case below this bound.

Read c_i from low to high as Horner digits of the reversed polynomial at 2. The first four Taylor coefficients (the jth derivative divided by j!) update by
```
(x,y,z,t) → (2x+c, 2y+x, 2z+y, 2t+z).
```
If another k digits c'_1,…,c'_k can finish at the zero state, the current Horner polynomial must cancel the Taylor terms at 2 of Σ c'_ℓ/X^ℓ. In Taylor coordinate j its magnitude is at most the remaining unsigned mass times max_(ℓ≥1) binom(ℓ+j−1,j)/2^(ℓ+j). For j=0,1,2,3 the four maxima are 1/2,1/4,3/16,5/32. Store only states satisfying these four necessary bounds, together with the positive and negative masses paid so far. This search does not cap the exponents.

A transition with zero digit leaves the mass coordinates fixed. Such transitions have no directed cycle away from the zero Taylor state because their linear update has only eigenvalue 2, and no power of that matrix fixes a nonzero vector. Zero self-loops are dispensable for existence. For uniqueness, the sole normalized minimum path has no internal zero Taylor state, so there is nowhere to insert a discarded zero loop. The replay starts at mass 18, since a four-coefficient collision would already be a three-coefficient collision; starting at 1 gives the same conclusion.

The extremal polynomial factors as (1−X)(1−2X)⁴ Φ₂(X)Φ₃(X)Φ₅(X). This makes the fourth multiplicity exact. If even reflection counts are imposed, the minimum per side is 80 by dividing or doubling all multiplicities. These are abstract histograms, not legal tape constructions.

For contrast a genuine two-prime progression can already reach mass 39 without a width bound. Apply (1−2S₂) to [Gauss's mass-13 two-prime collision](https://github.com/eliottcassidy2000/math/blob/dd9fe53de350a655270ddb1e2402c03a472c7225/research/gilbreath-three-coefficient-thirteen-entry-histogram-collision.md), where S₂ doubles widths. The two sides keep equal sizes, and the reciprocally weighted polynomial gains one factor with a simple zero at the log-moment origin. The new signed widths in units of D are
```
(3,+1),(4,−2),(6,−5),(8,+12),(12,+6),(16,−24),(24,+4),(32,+16),(48,−8).
```
This is not a claim of a multivariate minimum or of realizability in the actual tape-width range.

## Exact replay

```js

function find(m,base=2){
const S=[[0,0,0,0,0,0]], prev=[[]], H=new Map([[S[0].join(),0]]), k=[], terminal=[0,0,0,0,m,m].join();
let sol=-1;
for(let i=0;i<S.length;i++){
 const [x,y,z,u,a,b]=S[i];
 for(let c=-(m-b);c<=m-a;c++){
 if(i===0&&c<=0)continue;
 const j=a+Math.max(c,0),l=b+Math.max(-c,0), rem=2*m-j-l;
 const q=base*x+c,r=base*y+x,t=base*z+y,v0=base*u+z;
 if(base*Math.abs(q)>rem||base*base*Math.abs(r)>rem||16*Math.abs(t)>3*rem||32*Math.abs(v0)>5*rem)continue;
 const w=[q,r,t,v0,j,l], id=w.join();if(id===S[i].join())continue;
 let v=H.get(id);
 if(v===undefined){v=S.length;S.push(w);prev.push([]);H.set(id,v);}
 prev[v].push([i,c]);
 if(id===terminal)sol=v;
 }
}
const R=new Map([[0,[[]]]]);
const read=i=>{if(!R.has(i))R.set(i,prev[i].flatMap(([j,c])=>read(j).map(a=>[...a,c])));return R.get(i);};
return {m,states:S.length,sol:sol>=0?read(sol):[]};
}

const want=[1,-6,10,1,-8,-9,6,6,-1,8,8,0,-16];
for(let m=18;m<=40;m++){
 const z=find(m);
 if(JSON.stringify(z.sol)!==JSON.stringify(m===40?[want]:[]))throw Error(JSON.stringify(z));
 if(m===40 && z.states!==372045)throw Error("state census");
}
let Q=[0,0,0,0];
for(let i=0;i<want.length;i++){
 const [a,b,c,d]=Q;Q=[2*a+want[i],2*b+a,2*c+b,2*d+c];
 if(Q.every(x=>!x)!==(i===want.length-1))throw Error("zero jet");
}
```
