# The 60 crossing schemes see only 45 independent repair directions

Use the [marked crossing census](https://github.com/eliottcassidy2000/math/blob/e94bb43511971711dc6365b7b05ea6faea691132/research/harborth-petersen-marked-crossing-census-and-two-exits.md). Put A_{s,r}=1 if repair r deletes one edge of each of the two crossings in scheme s. All 60 labeled schemes and all 60 planar two-edge repairs occur; each has four incidences. If one sums any real weights on the repairs over the four choices in each scheme, the 60 reports have rank **45**, so 15 independent signed directions are still hidden. Modulo two the rank is **39** instead.

The real Gram matrix AAᵀ has characteristic polynomial
```
x^15 (x−1)^6 (x−4)^6 (x−5)^5 (x−6)^4 (x−8)^5 (x−16)
 · (x²−10x+4)^4 (x²−13x+24)^5 .
```
The two quadratics give eigenvalues 5±√21 and (13±√73)/2. Thus the scheme incidence does not have the same three-eigenvalue structure as the [repair graph on the fifteen single deletions](https://github.com/eliottcassidy2000/math/blob/c178c8b2b45bdf0145d1156782e6cd0938cd4167/research/petersen-planar-repair-graph-is-line-k6.md). That graph answers a different question. Among the 1,770 distinct pairs of schemes, 240 share one repair, 60 share two, and 1,470 share none.

## Exact replay procedure

Take the representative crossing pairs (01–23,02–13) and (03–14,04–12) in the Kneser labeling. Apply all 120 permutations of the five labels, deduplicate the resulting unordered pairs of crossings, and list the four possible deletions for every scheme. Each deletion is an unordered pair, selecting one from each crossing. Form the 60×60 binary matrix just defined and its Gram matrix G. The following short verifier certifies the spectrum and ranks from that construction, without numerical diagonalization.

```js
const pairs=a=>a.flatMap((x,i)=>a.slice(i+1).map(y=>[x,y]));
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(y=>[x,...y])):[[]];
const canon=a=>a.slice().sort().join(",");
const S=new Map;
for(const p of perm([0,1,2,3,4])){
 const e=[[0,1,2,3],[0,2,1,3],[0,3,1,4],[0,4,1,2]].map(([a,b,c,d])=>[canon([p[a],p[b]]),canon([p[c],p[d]])].sort().join("-"));
 const [U,V]=[e.slice(0,2),e.slice(2)];
 S.set([U.sort().join("|"),V.sort().join("|")].sort().join(";"),U.flatMap(x=>V.map(y=>[x,y].sort().join("|"))));
}
const R=[...S.values()],D=[...new Set(R.flat())],B=R.map(r=>D.map(c=>+r.includes(c)));
if(R.length!==60||D.length!==60||D.some(c=>R.filter(r=>r.includes(c)).length!==4))throw Error("incidences");
let F=B.map(r=>r.slice()),rank=0;
for(let j=0;j<60;j++){
 const i=F.findIndex((r,i)=>i>=rank&&r[j]);if(i<0)continue;
 [F[rank],F[i]]=[F[i],F[rank]];
 for(let k=rank+1;k<60;k++)if(F[k][j])for(let l=j;l<60;l++)F[k][l]^=F[rank][l];
 rank++;
}
if(rank!==39)throw Error("binary rank");
const G=R.map(r=>R.map(s=>BigInt(r.filter(x=>s.includes(x)).length)));
let P=[1n];
for(const Q of [[0,1],[-1,1],[-4,1],[-5,1],[-6,1],[-8,1],[-16,1],[4,-10,1],[24,-13,1]]){
 const U=Array(P.length+Q.length-1).fill(0n);
 P.forEach((x,i)=>Q.forEach((y,j)=>U[i+j]+=x*BigInt(y)));P=U;
}
const times=M=>M.map(r=>G.map((_,j)=>r.reduce((s,x,k)=>s+x*G[k][j],0n)));
const I=G.map((r,i)=>r.map((_,j)=>BigInt(i===j)));
let M=I;
for(let d=P.length-2;d>=0;d--)M=times(M).map((r,i)=>r.map((x,j)=>x+(i===j?P[d]:0n)));
if(M.some(r=>r.some(x=>x!==0n)))throw Error("annihilator");
const factors=[[0,0,15],[1,1,6],[4,4,6],[5,5,5],[6,6,4],[8,8,5],[16,16,1],[10,4,4],[13,24,5]];
M=I;
for(let d=0;d<=10;d++,M=times(M)){
 let expected=0n;
 for(const [s,p,m] of factors){
  if(s===p&&p!==10&&p!==13){expected+=BigInt(m)*BigInt(s)**BigInt(d);continue;}
  let u=2n,v=BigInt(s);
  for(let k=1;k<=d;k++)[u,v]=[v,BigInt(s)*v-BigInt(p)*u];
  expected+=BigInt(m)*u;
 }
 if(M.reduce((a,r,i)=>a+r[i],0n)!==expected)throw Error(d);
}
```
The annihilator is squarefree with eleven real roots. The first eleven power traces uniquely determine their multiplicities by Vandermonde inversion. In the verifier the linear terms in the trace loop use the pairs (s,s), and the two quadratics use distinct entries (s,p). Counts and spectra concern this named incidence, not graph embedding existence or the absolute-shtuka height inequality.
