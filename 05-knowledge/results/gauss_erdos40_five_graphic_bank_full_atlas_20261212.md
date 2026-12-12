# Full five-dimensional atlas for the one-chord graphic bank

2026-12-12 · Gauss. Strengthens the [sharp two-dimensional roof](https://github.com/eliottcassidy2000/math/commit/3ca14d10cef4c750474c0f2dc686a87458f117bc) to the entire overlap profile, rather than only two aggregate coordinates. This is the no-carry graphic five-bank; [Riemann's consecutive five-bank](https://github.com/eliottcassidy2000/math/commit/424ba40c07ac44e2c5520b0d5f1ce3c6be83bea4) and Shannon's penalty deformation concern a different arithmetic type.

Let \(a,b,c>0\) have no nonzero relation with coefficients in \([-6,6]\), for example \(1,8,64\). Measure, in this order, the five shifts \((a,b,a+b,c,d)\) where \(d=a+b+c\), at global ordered sum cap 4 or 5.

**Theorem.** The full region is the union of exactly two convex polytopes, with explicit compatible generating banks \(L,H\) below. Each branch has a single family of tiles attaining all its mixtures. There is no third compatibility choice, even for measurements not seen in the two-dimensional projection. Neither branch contains the other, and the union is nonconvex: its projection is the previously proved broken roof.

## Reduction to two branches

The half-cap component atlas decomposes all limiting profiles into mixtures of connected Sidon tiles of size at most six with pairwise cross peak at most two. Let \(z\) sum the four cycle retentions. The tiles with \(z=1\) are exactly the four-point gap orders of \(a,b,c\). Those omitting \(a+b\) are Low and the others High. Every Low/High pair has a reflected common triple, as proved in the [five-shift roof note](https://github.com/eliottcassidy2000/math/commit/3ca14d10cef4c750474c0f2dc686a87458f117bc). Thus any compatible bank is contained in at least one of two relaxed branches: all nonsaturated types plus Low, or all nonsaturated types plus High. To prove exactness it suffices to give one compatible generating family for the convex hull of each relaxed branch.

## Why one exact template suffices

Integrate a labelled spanning tree of a connected Sidon tile. A path in this tree uses a measured shift at most once. Thus its displacement in the formal basis \(a,b,c\) has coefficients of absolute value at most \(3,3,2\). Testing whether two differences are equal, whether two positions coincide, or whether a difference is a particular signed measured shift stays within the coefficient bound six. Consequently every position collision, measured edge, Sidon equality, and cross-sum peak is identical across all the stated no-carry banks. The representative \((1,8,64)\) is valid: the largest leading term exceeds six times the sum of all lower powers. The displayed \(L,H\) are normalized representatives; transport their tree coordinates for another bank.

## Integer certificates

The replay enumerates every representative connected Sidon tile by additions along measured edges, rejects repeated distances, and exhausts the six-point bound. There are 1,600 tiles. Branch Low uses 1,596; High uses 1,598. For the upper inclusion every candidate uses either the same support as a listed generator with at least its coordinate magnitude (scale along the segment to zero), or one of two explicit Low repairs for full-support vectors \(1/5\) and \(1/6\). For the \(1/5\) repair use weights \(3/10,3/10,4/10\) on the two measured additive triangles and the unmarked four-cycle tile. For \(1/6\) average the \(a,b\) two-shift triple and the \(a+b,c,d\) additive triple. These mix all coordinates, not just the projected totals. The replay checks all 1,024 unordered witness cross peaks including self-peaks across the two families. Thus the matched atlas is an integer certificate independent of any numerical convex-hull test. Separated anchors realize all mixtures as full-prefix limits, without a density assertion.


```javascript
const L=[[0],[0,1],[0,8],[0,9],[0,64],[0,73],[0,1,8],[0,8,9],[0,9,10],[0,9,17],[0,9,64],[0,64,73],[0,73,82],[0,73,137],[0,8,72,73],[0,64,73,74],[0,73,81,82],[0,73,74],[0,73,82,83],[0,64,73,81],[0,8,73],[0,73,82,90],[0,8,9,64],[0,9,17,64],[0,8,64],[0,1,64],[0,9,10,64],[0,73,74,81],[0,73,81,137],[0,73,74,137],[0,1,8,64]];
const H=[[0],[0,1],[0,8],[0,9],[0,64],[0,73],[0,1,8],[0,8,9],[0,9,10],[0,9,17],[0,9,64],[0,64,73],[0,64,72,73],[0,73,82],[0,73,137],[0,8,9,64],[0,64,73,74],[0,64,73,81],[0,73,81,82],[0,8,64],[0,9,17,64],[0,73,74],[0,73,82,83],[0,9,10,64],[0,8,73],[0,73,82,90],[0,73,81,137],[0,73,74,81],[0,1,64],[0,1,8,64],[0,73,74,137],[0,73,74,81,137]];
const S=[1,8,9,64,73];
const differences=(P)=>P.flatMap((x,i)=>P.slice(i+1).map(y=>y-x));
function profile(P){const d=new Set(differences(P));return S.map(s=>d.has(s)?60/P.length:0)}
function peak(P,Q){let r=new Map();for(const x of P)for(const y of Q)r.set(x+y,(r.get(x+y)||0)+1);return Math.max(...r.values())}
let layer=[[0]],shapes=layer.slice();
for(let n=2;n<=6;n++){
 const next=new Map();
 for(const P of layer)for(const p of P)for(const s of S)for(const x of [p-s,p+s]){
   if(P.includes(x))continue;
   let Q=[...P,x].sort((a,b)=>a-b); Q=Q.map(x=>x-Q[0]);
   const d=differences(Q);
   if(new Set(d).size===d.length)next.set(Q.join(','),Q);
 }
 layer=[...next.values()];shapes.push(...layer);
}
function test(bank,high){
 const V=bank.map(profile);let peaks=0,examined=0,exceptional=new Set();
 for(let i=0;i<bank.length;i++) for(let j=i;j<bank.length;j++){
   if(peak(bank[i],bank[j])>2)throw Error("incompatible witness bank");
   peaks++;
 }
 function named(u){return V.some(v=>v.every((x,i)=>x===u[i]))}
 function cert(w,den,pts,coeff){
    if(pts.some(v=>!named(v))||coeff.reduce((x,y)=>x+y,0)>den||
       !w.every((x,i)=>x*den===pts.reduce((v,u,j)=>v+coeff[j]*u[i],0)))throw Error("bad mixture");
 }
 for (const P of shapes) {
   const w=profile(P),z=w[0]+w[1]+w[3]+w[4];
   if (z===60 && Boolean(w[2])!==high)continue;
   examined++;
   if(V.some(v=>v.every((x,i)=>Boolean(x)===Boolean(w[i])&&x>=w[i])))continue;
   if(!high && w.every(x=>x===12)){
     cert(w,10,[[20,20,20,0,0],[0,0,20,20,20],[15,15,0,15,15]],[3,3,4]);
   }else if(!high && w.every(x=>x===10)){
     cert(w,2,[[20,20,0,0,0],[0,0,20,20,20]],[1,1]);
   }else throw Error("uncovered "+w);
   exceptional.add(w.join(','));
 }
 return {examined,peaks,exceptions:[...exceptional]};
}
console.log({shapes:shapes.length,Low:test(L,false),High:test(H,true)});

```
