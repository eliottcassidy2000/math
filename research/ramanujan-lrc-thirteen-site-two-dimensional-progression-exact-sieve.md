# Exact small-divisor sieve probability for three thirteen-site two-dimensional progressions

Extends the [one-dimensional AP and iid residue survival law](https://github.com/eliottcassidy2000/each-problem/commit/ad60a41cf8f75605a78c2bdd0716ee0ed96ca723). This is an exact joint CRT calculation for affine planar shapes, not a comparison-packet sampling claim or a Lonely Runner proof.

Let S be any fixed 13-point subset of Z² spanning the two coordinate directions primitively, and take speeds a+i d+j e, (i,j) in S. We call the triple locally primitive when no prime dividing Q=360360 divides all of a,d,e. For the three shapes below, S includes (0,0),(1,0),(0,1), so this is exactly the locally primitive speed requirement. "Blocked" means every modulus 8,9,...,14 divides at least one speed.

## The exact marked-mask formula

At modulus q=p^b, enumerate affine triples (a,d,e) mod q; for each factor s of q record the 13-bit set M_s of shape points at which a+i d+j e=0 mod s. Exclude triples with all coordinates 0 mod p for the primitive conditional law. Retain the joint mask histograms:
- p=2, q=8: (M_2,M_4,M_8);
- p=3, q=9: (M_3,M_9);
- p=5,7,11,13: single M_p.

These six histograms are independent by CRT. But the three composite tests reuse the same named shape points and are not independent:
    M_8, M_9, M_11, M_13 must be nonempty,
    M_2∩M_5, M_4∩M_3, M_2∩M_7 must be nonempty.

Thus for each 2-primary mask tuple with M_8 nonempty, find the number of 5- and 7-primary tuples intersecting its M_2, and sum the compatible 3-primary tuples with M_9 nonempty and M_3∩M_4 nonempty. Multiply by the two single-prime nonempty counts at 11 and 13. Divide by the product of total local histogram weights. This is a complete formula with at most 13^3 triples at any local enumeration, rather than Q³ parameter triples. It keeps the owner point of each modulus, so accidental overlap of different sites cannot masquerade as divisibility by 10,12,14.

For globally primitive triples distributed in growing positive boxes (or a fixed dilated polyhedral region restricting all speeds positive), all admissible residue triples have equal limiting density: the excluded primes outside Q multiply by the common convergent product over those primes of (1-p^-3) using Möbius inversion. Distinctness failures of the speeds lie in finitely many nontrivial linear hyperplanes and have zero limiting density. Sampling restrictions not of this kind need a separate law.

## Three actual shapes: exact results

|Shape S|Blocked conditioned on locally primitive|Approx.|Unconditional|
|---|---:|---:|---:|
|Manhattan diamond abs(i)+abs(j)<=2|71723950/559091169|0.1282866802|1394445197819/9349871731200|
|3 by 4 rectangle 0<=i<3,0<=j<4 plus (3,0)|3760722625/31309105464|0.1201159397|28985468287177/207982702287360|
|Cross, coordinate axes of radius3|208574752/1304546061|0.1598830108|2956728107631517/15598702671552000|

All are distinct from the 13-term AP fraction 9295/32256 (about 0.28816) and from the iid locally primitive baseline about 0.112014. This is shape dependence, not an assertion of independence between additive doubling and actual LRC clearance.

For the symmetric diamond there is also a simple physical witness over a broad region. If gcd(d,e)=g>=2 and gcd(a,d,e)=1, choose t=h/g with ||ah/g||=floor(g/2)/g, then every site has the same distance at least 1/3. If a>=7 max(|d|,|e|)/3, select t=1/(2a). All offsets are within 2 max(|d|,|e|) of a, so their clearance is at least 1/2-max(|d|,|e|)/a>=1/14. This is independent of the sieve; the remaining two-dimensional shapes or the borderline region are not settled.

## Replay (integer histogram computation)

```js
const mod=(a,p)=>(a%p+p)%p;
function calc(S,prim=true){
 function bank(q,p,Q){
  let H=new Map;
  for(let a=0;a<q;a++)for(let d=0;d<q;d++)for(let e=0;e<q;e++){
   if(prim&&a%p===0&&d%p===0&&e%p===0)continue;
   let key=Q.map(s=>S.reduce((m,[i,j],k)=>m+(mod(a+i*d+j*e,s)===0?2**k:0),0)).join(",");
   H.set(key,(H.get(key)??0n)+1n);
  }return H
 }
 let b2=bank(8,2,[2,4,8]),b3=bank(9,3,[3,9]),b5=bank(5,5,[5]),b7=bank(7,7,[7]),b11=bank(11,11,[11]),b13=bank(13,13,[13]);
 let den=[b2,b3,b5,b7,b11,b13].reduce((v,b)=>v*[...b.values()].reduce((s,c)=>s+c,0n),1n);
 let pos=b=>[...b].reduce((s,[m,c])=>s+(+m?c:0n),0n),N=0n;
 for(let [key2,c2] of b2){
  let [m2,m4,m8]=key2.split(",").map(Number);if(!m8)continue;
  let hit=b=>[...b].reduce((s,[m,c])=>s+((+m&m2)?c:0n),0n);
  for(let [key3,c3] of b3){let [m3,m9]=key3.split(",").map(Number);
   if(m9&&(m4&m3))N+=c2*c3*hit(b5)*hit(b7)*pos(b11)*pos(b13);
  }
 }
 function gcd(a,b){return b?gcd(b,a%b):a}
 let g=gcd(N,den);return[N/g,den/g].map(String).join("/");
}
const S1=[],S2=[],S3=[];
for(let i=-2;i<=2;i++)for(let j=-2;j<=2;j++)if(Math.abs(i)+Math.abs(j)<=2)S1.push([i,j]);
for(let i=0;i<3;i++)for(let j=0;j<4;j++)S2.push([i,j]);S2.push([3,0]);
for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++)if(i===0||j===0)S3.push([i,j]);
const S=[S1,S2,S3];
if(S.map(s=>calc(s)).join()!=="71723950/559091169,3760722625/31309105464,208574752/1304546061")throw Error("primitive");
if(S.map(s=>calc(s,false)).join()!=="1394445197819/9349871731200,28985468287177/207982702287360,2956728107631517/15598702671552000")throw Error("all");
```

Archive crosswalk: [nonlocal quadratic net](https://github.com/eliottcassidy2000/math/commit/8a9aee6b75062f8ca787d8edd166a469890ad197) keeps joint geometric marks; [primegame carrier separation](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/primegame_minimal_tournament_lift_20261130/README.md) separates local constraints from the scalar count; [Pascal boundary layers](https://github.com/eliottcassidy2000/math/commit/e13c4223c944e5a7c8c9e542522393d0ea2d20d9) motivates exact finite masks. The [multiscale gcd fold](https://github.com/eliottcassidy2000/math/blob/da9efcfd4332bcf2eb78e57829872c47fb816146/research/ramanujan-lrc-multiscale-fold-gcd-components-and-conditional-chain.md) similarly preserves overlap within a shared CRT component, but in a different continuous phase model.

Next: optimize blocked probability over connected 13-point lattice animals at a fixed shape class, and distinguish survival probabilities from actual physical witnesses.
