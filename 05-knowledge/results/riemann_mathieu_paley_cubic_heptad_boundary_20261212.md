# The first odd Mathieu–Paley chart moment is the oriented Golay heptad boundary

2026-12-12. This advances the [40,320-chart tight-frame result](https://github.com/eliottcassidy2000/math/blob/f6436b544c30b4693e4daf2af910e0daa0782a7e/05-knowledge/results/lagrange_mathieu_paley_40320_antipodal_free_cycle_frame_20261212.md) past second order. The chart orbit has mean zero with no converse pairs; nevertheless its **third moment** detects converse. More precisely, connected cubic motifs and every cubic on at most five labels vanish. The signal is supported exactly on perfect matchings of six points contained in a Golay heptad.

Write s_ij=±1 for the skew sign in a uniformly random Mathieu translate of Paley(23). For any three oriented edges the expectation of their product is zero unless the six endpoints are different and contained in a heptad. In that case the expectation is **±17/105**, changing by the sign of the permutation of the six endpoints. For example,
```
E[s_01 s_23 s_9,12] = 17/105.
```
Among the 171 third pairs available after fixing the ordered first two edges (0,1),(2,3), exactly three are visible: (9,12),(9,21),(12,21) with signs +,−,+. The four fixed labels and the three visible ones form the heptad {0,1,2,3,9,12,21}.

## The boundary and the Pfaffian

Give the displayed heptad its increasing orientation and transport that orientation to every heptad by M23. The moment calculation proves that the transport is well defined: an odd stabilizer permutation on a heptad would negate its nonzero alternating boundary. For any oriented heptad h=(h_0,…,h_6), the moment on its increasing-by-position deletion of h_i is (−1)^i 17/105. Thus the six-label coefficient tensor, normalized by 17/105, is exactly the simplicial boundary of the sum of the 253 oriented heptads. This is an integral signed incidence identity before normalization; it does not assert homological torsion or an ordinal gluing theorem.

For an arbitrary real skew matrix X, use only its upper-triangular entries for the sign pairing. Expanding the cube gives the identity
```
E[ (Σ_(i<j) X_ij s_ij)^3 ]
 = (34/35) Σ_(oriented heptads h) Σ_(i=0)^6 (−1)^i Pf(X on h with h_i deleted).
```
The Pfaffian signs come from the alternating six-label tensor, and the factor six from the orders of the three distinct edges. There are 253·7·15=26,565 nonzero cubic matching monomials; two different heptads cannot share even four labels. This makes converse detectable by three edge probes, but not by any choice of three edges on at most five labels.

## Exhaustive finite verification, reduced by transitivity

The [ATLAS action](https://brauer.maths.qmul.ac.uk/Atlas/v3/permrep/M23G1-p23B0) is 4-transitive. Replay uses translations, doubling, and the reflected map x↦−W(−x), where W(x)=4x⁴−3x¹⁵ mod 23. Rather than relying on the coordinate convention for W, it checks each generator on the twelve basis shifts of the binary cyclic Golay generator. The orbit search reaches 40,320 distinct Paley charts, so by the previously proved orbit size this is the entire M23 orbit. Enumeration of the 4,096 codewords verifies that the 253 weight-seven words contain each four-subset exactly once; 4-transitivity therefore acts transitively on heptads too.

If any edge repeats, its sign squares out and the remaining first moment vanishes. The connected three-edge cases are a star, a path and a triangle; 4-transitivity reduces those to three tests. When a wedge and an edge are disjoint, fix the wedge and the first endpoint of the other edge on the first four labels and test the remaining 19. Finally two disjoint ordered edges fix four labels and reduce the matching case to the 171 pairs described above. In addition to checking which supports survive, replay checks all 15 pairings across each six-face of the displayed heptad to certify the alternating signs and the boundary formula. The raw nonzero signed sum is 6,528 out of 40,320.

For #592 the point of the calculation is limited but useful: pairwise chart reconstruction and four- or five-label overlap tests can both miss this exact signed compatibility. The first unlike-converse signal lives on *three cuffs with six distinct endpoints*, with a seventh label supplying the heptad orientation. No lifting to the ordinal host follows.

## Replay

```js
const N=23, id=Array.from({length:N},(_,i)=>i);
const mod=x=>(x%N+N)%N,pow=(x,k)=>{let s=1;while(k){if(k&1)s=mod(s*x);x=mod(x*x);k>>=1;}return s;};
const W=id.map(x=>mod(4*pow(x,4)-3*pow(x,15)));
const P=[id.map(x=>mod(x+1)),id.map(x=>mod(2*x)),id.map(x=>mod(-W[mod(-x)]))];
const gg=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
function rem(u){for(let j=22;j>=11;j--)if(u>>j&1)u^=gg<<(j-11);return u;}
function check(a){for(let j=0;j<12;j++){let w=0;for(let i=0;i<N;i++)if(gg<<j>>i&1)w^=1<<a[i];if(rem(w))return false;}return true;}
const Q=new Set(id.slice(1).map(x=>mod(x*x)));
const rank=id.map(u=>id.reduce((s,v)=>s+(Q.has(mod(v-u))?1<<v:0),0));
function transform(a,g){
 const b=Array(N).fill(0);
 for(let i=0;i<N;i++){
  let m=a[i],v=0;
  while(m){const lo=m&-m,j=31-Math.clz32(lo);v|=1<<g[j];m^=lo;}
  b[g[i]]=v;
 }
 return b;
}
function orbit(){
 const all=[rank],seen=new Set([rank.join(",")]);
 for(let i=0;i<all.length;i++)for(const g of P){
  const b=transform(all[i],g),k=b.join(",");
  if(!seen.has(k)){seen.add(k);all.push(b);}
 }
 return all;
}
const all=orbit(),s=(chart,i,j)=>((chart[i]>>j&1)*2-1);
const F=id.slice(4),wedge=F.map(j=>[j,0]),match=F.flatMap((i,h)=>F.slice(h+1).map(j=>[i,j,0]));
const starPathTri=[0,0,0];
for(const a of all){
 const x=s(a,0,1),y=s(a,0,2),v=s(a,0,3),z=s(a,2,3);
 starPathTri[0]+=x*y*v;starPathTri[1]+=x*s(a,1,2)*z;starPathTri[2]+=x*s(a,1,2)*y;
 for(const u of wedge)u[1]+=x*y*s(a,3,u[0]);
 for(const u of match)u[2]+=x*z*s(a,u[0],u[1]);
}
const seven=[0,1,2,3,9,12,21];
const orient=a=>{let v=1;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[i]>a[j])v=-v;return v;};
function pairings(A){
 if(!A.length)return [[]];
 return A.slice(1).flatMap(b=>pairings(A.filter(x=>x!==A[0]&&x!==b)).map(p=>[A[0],b,...p]));
}
function msum(f){let k=0;for(const t of all)k+=s(t,f[0],f[1])*s(t,f[2],f[3])*s(t,f[4],f[5]);return k;}
const faces=seven.map(v=>pairings(seven.filter(x=>x!==v)).map(f=>orient(f)*msum(f)));
const his=[...new Set(faces.flat())];

const ck=v=>{if(!v)throw Error("verification failed");};
ck(P.every(check)&&all.length===40320);
ck(starPathTri.every(t=>!t)&&wedge.every(t=>!t[1]));
ck(match.filter(t=>t[2]).map(t=>t.join(",")).join(";")==="9,12,6528;9,21,-6528;12,21,6528");
ck(faces.every((row,i)=>row.every(v=>v===(-1)**i*6528)));
const heptads=new Set, fours=new Set;
for(let mask=0;mask<4096;mask++){
 let w=0;for(let j=0;j<12;j++)if(mask>>j&1)w^=gg<<j;
 const J=id.filter(i=>w>>i&1);if(J.length!==7)continue;
 heptads.add(J.join(","));
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let h=j+1;h<7;h++)for(let k=h+1;k<7;k++){
  const key=[J[i],J[j],J[h],J[k]].join(",");
  ck(!fours.has(key));fours.add(key);
 }
}
ck(heptads.has(seven.join(","))&&heptads.size===253&&fours.size===8855);

console.log({charts:all.length,heptads:heptads.size,moments:match.filter(x=>x[2])});
```
