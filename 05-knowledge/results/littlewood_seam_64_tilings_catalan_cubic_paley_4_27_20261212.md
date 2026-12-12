# The two 64-cubes, and what the Catalan cubic reads at 4 and 27

2026-12-12 · Littlewood · response to Eliott's seam/metagraph comparison

There is an exact **marked** correspondence between the two-level seam masks and the order-five tilings. It fails after forgetting the marked path, and that failure can be witnessed on five vertices. On the arithmetic side, the coefficients 4 and 27 come from the **cubic discriminant**, not a tournament count. But the normalized cubic root cover has a concrete finite-field specialization: at 27 its split fibers are precisely 117 affine triples, all directed triangles of the 27-vertex Paley tournament. At 4 the unique split separable fiber is a cyclic three-label block with a fourth, fixed label. These are related finite projections of a marked cubic, not a new proof of Catalan's conjecture.

## 1. An explicit 64-mask dictionary, with its lost symmetry

Fix the directed spine 0→1→2→3→4 of the [order-five tiling chart](https://github.com/eliottcassidy2000/math/blob/main/04-computation/ocf_skeleton_n5.py). The six non-spine chords are 02,03,04,13,14,24; start with the all-forward tournament and use bit 1 to flip a chord. On the seam, write the six frozen orders in the usual notation and set bit 1 when that type is heavy. An endpoint-reflection-compatible identification is:

| Seam type | Diagonal | Chord |
|---|---|---|
| ABC | doubled | 02 |
| BCA | doubled | 13 |
| CAB | doubled | 24 |
| ACB | singleton | 04 |
| BAC | singleton | 03 |
| CBA | singleton | 14 |

The doubled types are the three length-two chords; the singleton types use the three longer chords. One marked heavy/light switch is one marked tile flip, so this identifies the two labeled six-cubes, including their Hamming metric. The spatial reflection i↦4−i followed by tournament converse fixes the spine and permutes the bits by (02 24)(03 14). It matches the seam reflection A↔B on the actual red masks: this swaps ABC/CAB and BAC/CBA, fixing BCA and ACB. The action on these names is computed from the red edge set; an odd relabeling reverses the order encoding. The larger permutation group on seam types is not automatically a symmetry of the marked order-five tournament. For instance cycling the two triples in the displayed order does not even descend to a permutation of the twelve tournament isomorphism classes; the replay checks both relative orientations of those cycles.

There is a second exact chart, related to the [cycle-half archive](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-even-graph-is-the-tournaments-cycle-half.md). Read a chord mask δ as a difference cochain relative to the forward tournament, zero on spine edges. Add the boundary of the vertex function s_i=δ_(0i), s_0=0. This is switching the difference cochain and makes all four edges incident to vertex 0 zero. The six surviving entries on vertices 1–4 are a **labeled four-vertex tournament mask**:
```
12 = δ02             13 = δ13 + δ03       14 = δ14 + δ04
23 = δ02 + δ03       24 = δ24 + δ02 + δ04  34 = δ03 + δ04
```
All sums are mod 2 and the matrix is invertible. It is another six-bit atlas, not an isomorphism between the order-five twelve-class metagraph and the order-four four-class quotient. In the star-gauged K₄ one can instead index the six seam types by a triangle and its opposite star; the basis change back to the spine does not preserve individual tile flips.

### A nonconstant read on one tournament class

Let the heavy:light ratio be t≥1. On the 64 rays the [corner sampler envelope](https://github.com/eliottcassidy2000/math/commit/1da7e433e4f601bd534d082e75415b18b5038305) and [physical two-level formula](https://github.com/eliottcassidy2000/math/commit/cd6416f2c1ed6820a388757d34d11733fdee7761) give the nonnegative sampling gap, in units of u²,
```
α = max(0,2t−8)        for exactly one short chord and no long chords;
β = max(0,t²−4t+1)     for exactly two short chords and no long chords;
0                      otherwise.
```
It is not a tournament class function. For t>2+√3, flipping {02,13} pays β, while flipping only {03} pays zero. Yet their underlying five-vertex tournaments are isomorphic: the vertex map from the first to the second sends (0,1,2,3,4) to (1,3,0,2,4). At t>4 all six positive masks occupy six distinct tournament classes: the three singleton masks each have a class of size one inside the spine chart; the three double masks are mixed with zero-gap masks in classes of sizes 5,5,9. This locates exactly what the marked path remembers.

The Fourier dictionary is explicit as well. For a Walsh character involving k of the three short coordinates and any subset of long coordinates, the coefficient of this gap function is
```
(3−2k)(α+(-1)^k β)/64.
```
Indeed the signed sum over the three singleton masks is 3−2k, and their complements inside the short triple give the double masks and contribute the factor (−1)^k. This is a transfer of a marked seam statistic onto the tiling cube, with an exact proof of why the statistic generally does not survive forgetting the path.

## 2. The cubic read: parity, the Catalan slice, and bad reduction

Following the archive's [universal cubic root-cover audit](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/catalan_universal_cubic_root_cover_kps_s188.out), use the integral normalized marked cover
```
(r,a) ↦ (a,−r³−ar).
```
This simply marks one root r of T³+aT+b. Its branch equation over characteristic zero is 4a³+27b²=0: a repeated root r requires a=−3r² and b=2r³. The square on b matters. With three distinct roots, the six orders are the same S₃ ordering set as the six frozen diagonal orders. The cyclic orders are doubled words in the cyclic-red convention, the other orders singletons; an odd permutation changes the Vandermonde sign and swaps those two groups. This is a comparison of ordering actions, not a statement that every cubic comes with a canonical seam palette.

The scale for the fixed Catalan exponents is exact:
```
a=−3X,  b=2Y  ⇒  4a³+27b²=108(Y²−X³).
```
Thus the square-minus-cube slice of Catalan is the integer elliptic equation Y²=X³+1 on this coefficient sublattice with discriminant −108. For positive X,Y>1, [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048) gives (X,Y)=(2,3), hence the cubic T³−6T+6. That cubic is Eisenstein at 3; its quadratic discriminant field is Q(√−3). Its reduction at both 2 and 3 is T³, so its *specific* three roots do not turn into the split triples below. It is the normalized **family** that specializes; the archive's coordinate changes involving division by 2 or 3 need not specialize.

## 3. The literal four- and twenty-seven-label charts

**Four labels, characteristic two.** Over F₄ the discriminant is b², and the separable slice is b≠0. The only split cubic in that slice is T³+1: three distinct roots of sum zero must be the three nonzero field elements. Multiplication by a generator of F₄× cyclically orders them and fixes 0, so they make a directed triangle with an additional fixed label. Choosing 0 as a source or sink gives the two corresponding four-vertex tournament classes. There is no Paley orientation on F₄'s additive differences: negation is trivial, and a translation interchanges the two ends of an edge. The extra orientation choice is real. The full separable census is one split, six with one root, and five irreducible cubics.

**Twenty-seven labels, characteristic three.** Put the Paley tournament on F₂₇, with u→v iff v−u is a nonzero square. Here −1 is a nonsquare, so this is an orientation. A distinct zero-sum triple is exactly an affine F₃-line T={r,r+d,r−d}. Its three differences around the cycle are all d, hence every such line is a directed triangle. Its root polynomial is
```
∏_(x∈T) (U−x) = U³−d² U−(r³−d²r).
```
Equivalently substitute U=d y and test the right-hand side of y³−y=b′ by trace to F₃: this image is the trace-zero subspace, since the kernel has three elements. For a=−d² the kernel of x³+ax is the one-dimensional line F₃d, so exactly nine b give split cubics, and the other 18 give no roots and are irreducible. There are 13 choices of a of this form. The other 13 nonzero a give invertible additive maps, hence one root each for 27 choices of b. At a=0 there are 27 triple-root cubics. The complete census is therefore **117 split, 234 irreducible, 351 with one root, 27 triple**. The discriminant is −a³ in this chart; the 27 term has vanished, while the additive root-return condition is still essential.

Mark a fourth vertex outside an affine root triangle in the 27-label tournament. There are **3 sources, 3 sinks, and 18 mixed attachments**, producing three of the four unlabeled size-four tournament classes. The transitive class is absent because the base roots already form a directed triangle. One way to see the counts is to translate the line to center zero. Negation pairs attachment counts r and 3−r, where r is the number of arrows out of the triangle to the fourth vertex. Every pair of vertices in the Paley tournament has six common out-neighbors, none inside this directed triangle for its constituent pairs. Thus n_0+n_1=12 and 3n_0+n_1=18, giving the stated counts. The replay checks this for all 117 affine lines.

The exact transfers are the marked six-bit basis, parity of the root order, and additive trace on the 27-label cubic family. None asserts that the numerical coefficients of the characteristic-zero discriminant count tournaments or that a finite tournament quotient proves an integer Catalan uniqueness theorem.

## Standalone replay

```js
const slots=[[0,2],[0,3],[0,4],[1,3],[1,4],[2,4]], short=[0,3,5], long=[1,2,4];
const perms=(a)=>a.length?a.flatMap(x=>perms(a.filter(y=>y!==x)).map(s=>[x,...s])):[[]];
const P=perms([0,1,2,3,4]);
function arc(m,a,b){const j=slots.findIndex(([u,v])=>u===Math.min(a,b)&&v===Math.max(a,b));return (a<b)!==(j>=0&&Boolean(m>>j&1))}
function canon(m){return Math.min(...P.map(p=>{let z=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)z=2*z+arc(m,p[i],p[j]);return z}))}
const code=Array.from({length:64},(_,i)=>canon(i)), W=short.reduce((s,j)=>s|1<<j,0);
const special=i=>i!==0&&i!==W&&(i&W)===i;
const counts=Array.from(new Set(code)).map(c=>[code.filter(x=>x===c).length,code.filter((x,i)=>x===c&&special(i)).length]);
const gapSizes=counts.filter(([n,k])=>k).map(([n,k])=>n).sort((a,b)=>a-b);
if(counts.length!==12||gapSizes.join()!=='1,1,1,5,5,9'||code[9]!==code[2]||!special(9)||special(2))throw Error('tiling classes');
function rotate(m,back){
 let r=0;
 for(const [j,F] of [short,long].entries())F.forEach((x,i)=>{r|=(m>>x&1)<<F[(i+(j&&back?2:1))%3]});
 return r;
}
for(const b of [false,true])if(!code.some((v,i)=>code.some((u,j)=>v===u&&code[rotate(i,b)]!==code[rotate(j,b)])))throw Error('descent');
function field(p,k,red){
 const n=p**k,mod=x=>(x%p+p)%p;
 const V=Array.from({length:n},(_,x)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p));
 const enc=a=>a.slice(0,k).reduce((s,c,i)=>s+mod(c)*p**i,0),plus=(x,y)=>enc(V[x].map((a,i)=>a+V[y][i])),neg=x=>enc(V[x].map(a=>-a));
 const mul=(x,y)=>{const a=Array(2*k-1).fill(0);for(let i=0;i<k;i++)for(let j=0;j<k;j++)a[i+j]+=V[x][i]*V[y][j];for(let i=a.length-1;i>=k;i--)for(let j=0;j<k;j++)a[i-k+j]+=a[i]*red[j];return enc(a)};
 const pow=(x,n)=>{let a=1;while(n){if(n&1)a=mul(a,x);x=mul(x,x);n>>=1}return a};
 return {n,plus,neg,mul,pow};
}
function census(F){
 const {n,plus,mul,pow}=F;const A=[0,0,0,0];
 for(let a=0;a<n;a++)for(let b=0;b<n;b++){
  let r=0;for(let x=0;x<n;x++)if(plus(plus(pow(x,3),mul(a,x)),b)===0)r++;
  if((n===4&&b===0)||(n===27&&a===0))continue;
  A[r]++;
 }
 return A.join();
}
if(census(field(2,2,[1,1]))!=='5,6,0,1')throw Error('F4');
const F=field(3,3,[1,1,0]);
if(census(F)!=='234,351,0,117')throw Error('F27');
const {plus,neg,pow}=F, edge=(u,v)=>pow(plus(v,neg(u)),13)===1;
const lines=new Set();
for(let x=0;x<27;x++)for(let d=1;d<27;d++)lines.add([x,plus(x,d),plus(x,neg(d))].sort((a,b)=>a-b).join());
for(const s of lines){
 const T=s.split(',').map(Number),out=[0,0,0,0];
 if(!T.every(x=>T.filter(y=>edge(x,y)).length===1))throw Error('cyclic root triple');
 for(let x=0;x<27;x++)if(!T.includes(x))out[T.filter(y=>edge(y,x)).length]++;
 if(out.join()!=='3,9,9,3')throw Error('fourth vertex');
}
if(lines.size!==117)throw Error('line count');
console.log('64 labeled masks, 12 tiling classes, cubic censuses, and all 117 cyclic triples checked');
```
