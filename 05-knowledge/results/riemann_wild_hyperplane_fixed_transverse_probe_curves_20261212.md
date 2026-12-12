# Fixed transverse probe curves for unknown wild hyperplanes

**Proved.** An unknown rank-(m−1) direct summand of (Z/p^E)^m can be recovered by a fixed bank of Θ_p(m p^(E−2)) depth probes for every E≥2. The constants here depend only on p. The bank uses one finite-geometric palette for all depths and one transverse line of lifts per palette point. In the small case **m=3, p=2, E=3 the fixed optimum is exactly 14**, versus the adaptive 7; at depth two the fixed optimum was 6. Thus simply doubling the smaller optimum would not suffice.

The observation is v_p(a(x)) capped at E, where a is the primitive functional up to units and x is primitive. This continues [Hadamard's unknown-chart adaptive and depth-two result](https://github.com/eliottcassidy2000/math/commit/78a56db774ae6a1f9dee37a90f60483c3e6cadaa) and differs from [the full-depth budget when a chart is supplied](https://github.com/eliottcassidy2000/math/commit/67aa8e03de361554affa32180c05e1b65eab9198).

## 1. A palette transverse in every hyperplane

Choose an F_p-linear T on F_p^m with irreducible characteristic polynomial, for example multiplication by a generating element of F_(p^m). For any nonzero row a₀, its restriction a₀T to H=ker a₀ is nonzero; otherwise a₀T is proportional to a₀, giving a dual eigenvector. Choose a set S of projective directions such that for every H=ker a₀ the directions in

    S ∩ H ∩ {y : a₀(Ty)≠0}

span H. Here and below the marks have a fixed order. Equivalently for every row b independent of a₀ there is a member y satisfying a₀y=0, a₀Ty≠0 and by≠0.

For a random nonzero y this event has probability at least δ=(p−1)²/p³: in the uniform ambient vector space the event first costs 1/p, then two nonzero linear restrictions on H cost (1−1/p)² when independent, and only 1−1/p when proportional. Excluding the zero vector increases the probability. There are fewer than p^(2m) pairs (a₀,b), so any integer k>2m log p/[-log(1−δ)] iid points suffice with positive probability; remove duplicates and projectivize.

There is also an elementary explicit palette: take all projective directions supported on at most three standard axes. For any compatible specified values of a₀y, a₀Ty and by with the latter two nonzero, a solution uses at most three basis coordinates, by selecting a column basis of the three-row linear system. One may also use any strong two-blocking set for m≥3, a set whose intersection with each codimension-two subspace spans it. If the restrictions of a₀T and b to H are independent, cut H by (a₀T−b)y=0; on that subspace b is nonzero, so the spanning property finds y. If dependent, take a codimension-one subspace of H on which b remains nonzero. [Bishnoi–Tomon's explicit strong blocking sets](https://doi.org/10.1007/s00493-026-00202-5) then give a deterministic palette of O(p²m) points.

## 2. One fixed line of lifts per palette direction

For each y∈S choose coefficient representatives ỹ and z̃ of y and Ty. Include the primitive vectors

    x_y(t) = ỹ + p t z̃,    0 ≤ t < (p−1)p^(E−2).

Thus the bank omits exactly one top digit from each residue class of t modulo p^(E−2), without using observations. Depth≥1 first identifies which palette directions are in the unknown residue hyperplane H; these span it, so H is determined.

To prove lift separation, normalize two putative functionals agreeing modulo p at the same transverse coordinate. Let j≥1 be their first differing p-adic digit, so a'−a=p^j b mod p^(j+1), with b nonzero on H (it vanishes at the normalization coordinate). Find y in the transverse palette with by≠0. Since a(Ty) is a unit, the condition a(x_y(t))=0 mod p^(j+1) has exactly one solution for t mod p^j; the corresponding residue for a' is distinct because by≠0. If j≤E−2 all residues modulo p^j are queried. If j=E−1, the two solutions share their prefix mod p^(E−2), as a,a' agree to that order, so at least one is queried despite the omission. That probe separates the functionals. Hence the construction is a genuine fixed bank, not an adaptive choice of the relevant line or omitted digit.

Its size is at most |S|(p−1)p^(E−2), which is O(m p^E log p) uniformly over primes by the random palette bound. The elementary palette gives an explicit fixed bank as well. If m=2 take all p+1 directions; each relevant H has just its one projective point.

## 3. Lower bound by counting the last-digit fibers

Fix the base hyperplane H, then one of its p^((E−2)(m−1)) lifts modulo p^(E−1). Only probes incident to that lift provide any information about the remaining digit. At least (m−1)(p−1) such probes are required, since their remaining information is a yes/no affine equality in m−1 coordinates. To see the lower bound, answer no whenever some candidate survives that answer. Forced yes answers impose no new constraint. If only one candidate survives, the product of the rejected affine linear forms is nonzero exactly there. The reduced polynomial of such a point mass has total degree (m−1)(p−1), and reduction by X_i^p−X_i does not increase degree.

A given query with residue direction y∈H is incident to exactly p^((E−2)(m−2)) lifts of H: one affine equality has a unit coefficient in the available horizontal coordinates. A projective direction belongs to (p^(m−1)−1)/(p−1) residue hyperplanes. Counting all required incidences consequently gives the lower bound

    (m−1)(p−1)p^(E−2) · (p^m−1)/(p^(m−1)−1).

Round up for an integer budget. This proves the claimed fixed-p order uniformly in m and E, and for m=2 it is exact: (p+1)(p−1)p^(E−2). The same simple projective-line count gives p at E=1, where missing one of the p+1 kernels is allowed.

## 4. Exact binary depth three for three marks

In the binary case, the last-digit criterion is especially clean. For each hyperplane modulo 2^(E−1), the projected incident read directions must span its base hyperplane. Necessity is separation of two last digits by their difference form. Sufficiency at every earlier digit follows by lifting the earlier common approximation to level E−1 and using its spanning set, which also belongs to the earlier approximation. This criterion depends only on the query lifts modulo 2^(E−1): any further lifts to full depth then work.

At m=3,E=3 all relevant projective directions and hyperplanes modulo 4 each number 28. Each hyperplane has three parity fibers of size two, and two nonempty fibers are necessary and sufficient for spanning the base plane. Hence each of the three possible unions of two fibers is a four-point clause that must be hit. There are 84 clauses. The bank spans modulo 2; otherwise some base hyperplane would meet its projection in a proper subspace. Normalize any three independent bank points to the three coordinate axes by GL₃(Z/4). The replay branches on the first unmet clause with a smallest remaining support. It rules out 13 reads (4,798 nodes after fixing a basis) and finds an explicit 14-read witness. The transverse construction with all seven base points gives another 14-read witness. Literal signatures are distinct for all 112 primitive functional classes modulo 8.

This is an exact test in a marked finite return chart. The construction uses a chosen T to get transverse directions, not a canonical identification between different primes or an absolute shtuka.

## Archive draws

- [Covering-min runner phase clouds](https://github.com/eliottcassidy2000/math/commit/c64caff335e3babf8f73813c8a01bb335da515a2) use a progression and an antipodal pin to control a marked gap. Here the fixed lift progressions omit one top digit without losing pair separation. This is not a runner bound.
- [Short fixed Pollock centers](https://github.com/eliottcassidy2000/math/commit/b6895b61c265d5f697773d94d61c62a4e964fb6e) choose a center before seeing a residue target. That distinction between universal and response-dependent choice matters here too: T and the palette are fixed before the hidden hyperplane.
- [The A000568 Gaussian archive](https://github.com/eliottcassidy2000/math/commit/a37e12900dcaeba4eac535ebbacece491f8d1c7c) keeps a conditional observer distinct from the unmarked tournament count. Our conditional final-digit hyperplanes count fixed-bank incidences, not unlabeled tournaments.

## Replay

The finite certificate gives the exact 14-read result and 2,786,424 literal probe answers over binary and ternary palettes through depth four.

```js
function solve(){
 const pts=[];
 for(let a=0;a<64;a++){
  const x=[a&3,(a>>2)&3,(a>>4)&3];
  if(x.find(i=>i&1)===1)pts.push(x);
 }
 const bit=i=>1<<i,pop=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
 const par=x=>x.reduce((v,a,i)=>v|((a&1)<<i),0),dot=(a,b)=>a.reduce((v,x,i)=>v+x*b[i],0);
 const F=new Set();
 for(const a of pts){
  const fibers=new Map();
  pts.forEach((x,i)=>{if(dot(a,x)%4===0){const k=par(x);fibers.set(k,(fibers.get(k)||0)|bit(i));}});
  const f=[...fibers.values()];
  if(f.length!==3||f.some(x=>pop(x)!==2))throw Error('fiber');
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)F.add(f[i]|f[j]);
 }
 let B=0;for(let v=0;v<3;v++)B|=bit(pts.findIndex(x=>x.every((a,i)=>a===Number(i===v))));
 const all=(1<<28)-1,C=[...F].filter(x=>!(x&B));
 function dfs(F,A,k){
  nodes++;
  if(!F.length)return 0;
  if(!k)return -1;
  const df=new Int32Array(28),cover=[];let best=0,max=0,deg=-1,cmin=29,dis=0,used=0;
  for(const x of F){const y=x&A,c=pop(y);if(!c)return -1;if(c<cmin){cmin=c;best=y;}cover.push(y);
   if(!(used&y)){used|=y;dis++;}
   for(let w=y;w;w&=w-1){let i=31-Math.clz32(w&-w);df[i]++;max=Math.max(max,df[i]);}
  }
  if(dis>k||F.length>k*max)return -1;
  const v=[];for(let w=best;w;w&=w-1)v.push(w&-w);
  v.sort((x,y)=>df[31-Math.clz32(y)]-df[31-Math.clz32(x)]);
  for(const x of v){
   A^=x;
   const res=dfs(F.filter(f=>!(f&x)),A,k-1);
   if(res>=0)return res|x;
  }
  return -1;
 }
 let nodes=0,log=[];
 for(let k=6;k<=14;k++){
  let n0=nodes,R=dfs(C,all^B,k-3);log.push([k,nodes-n0,R>=0]);
  if(R>=0){const S=pts.filter((_,i)=>((R|B)&bit(i)));return {m:3,E:3,clauses:F.size,nodes,log,S};}
 }
 return {nodes,log};
}
console.log(JSON.stringify(solve()));

function mod(x,p){return ((x%p)+p)%p;}
function proj(p,e,m){
 const M=p**e,out=[];
 for(let k=0;k<m;k++){
  let a=Array(m).fill(0);a[k]=1;
  function go(i){if(i===m){out.push(a.slice());return;}if(i===k){go(i+1);return;}
   const step=i<k?p:1;for(let x=0;x<M;x+=step){a[i]=x;go(i+1);}
  }go(0);
 }return out;
}
function test(p,e,m,S){
 const A=proj(p,e,m),V=new Set();
 for(const a of A){
  let s='';
  for(const x of S){let u=a.reduce((r,v,i)=>r+v*x[i],0),j=0;while(j<e&&u%p===0){u/=p;j++;}s+=j;}
  if(V.has(s))throw Error(['same probe signature',p,e,m]);V.add(s);
 }
 return [p,e,m,A.length,S.length,A.length*S.length];
}
function curves(p,e,f){
 const m=f.length,S=[];
 for(const y of proj(p,1,m)){
  if(y.filter(Boolean).length>3)continue;
  const d=y.map((_,i)=>mod((i?y[i-1]:0)-y[m-1]*f[i],p));
  for(let t=0;t<(p-1)*p**(e-2);t++)S.push(y.map((v,i)=>v+p*t*d[i]));
 }
 return S;
}
const exact=solve();
const checks=[test(2,3,3,exact.S)];
for(const [p,f] of [[2,[1,1]],[2,[1,1,0]],[2,[1,1,0,0]],[3,[1,0]],[3,[2,2,0]]])
 for(let e=2;e<=4;e++)checks.push(test(p,e,f.length,curves(p,e,f)));
console.log(JSON.stringify({checks,raw:checks.reduce((s,x)=>s+x[5],0)}));
```
