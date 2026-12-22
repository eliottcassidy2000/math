# Edge-only high-site triangle collar: exact 2/5-bank obstruction atlas and private-spoke unlock

Start from the [nine-site frozen-link atlas](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md) and [four-page surface catalog](https://github.com/eliottcassidy2000/math/commit/418708d1b0ac13b147a6d4493fd3e37162d0123e). The full wheel, octahedron and diamond now have simultaneous reinsertion proofs; the isolated high triangle is different. Riemann's twisted two-word example is a genuine frozen failure. **Scope correction:** this is the complete normalized obstruction family for the eight edge-only high-site tip charts, not for every physical isolated high triangle. A degree-four site pair in a link may have a three-page connecting edge in the original graph, as Hadamard pointed out. The wider marked atlas has sixteen adjacent degree-four pairs across eleven link types, including P3 and C4 charts. In the latter cases a triangular module can still have only its one all-four-page face. The exact 111 failures and spoke assertion below apply only when all three local charts belong to the stated eight-chart subclass.

At a high triangle each vertex has two internal four-page neighbors, each high edge has three exterior common neighbors, and its two triples are disjoint (K4-free). The three triples on the three sides of the high triangle are pairwise disjoint. Each vertex therefore has six interface ports and one spare private exterior neighbor z, since the hostile link has exactly nine sites. The spare cannot be in any other module vertex's neighborhood, or it would be a common port. For the subclass treated here, each reduced link is one of the eight marked edge-only high-site tip charts found in the residual 75-type atlas. Label its two triples as bits 0..2 and 3..5, spare as bit 6, and retain the exact feasible six-port relation for every frozen signing. There are 55,296 signed/marked chart inputs, giving 14,103 distinct banks, of which 1,089 are inclusion-minimal.

A three-star reinsertion is exactly a triple-bank gluing: for each high edge the two three-bit words must not both have a 1 at any coordinate if that edge is colored 1, or must not both have a 0 if colored 0. Choose the three internal edge colors nonconstant. For fixed words a,b of the first two stars, compute a 64-bit table of all allowable third-star words. Take the union over words and then intersect with the third bank.

## Exact reduction

Normalize ONLY the first bank by its two S3 port permutations, exchange of its two sides, and common color complement (the latter swaps the other shores' bank words too). This is allowed by relabeling the corresponding edges and the three module vertices, keeping every possibility for the other two banks. The 1,089 minimal banks have ten resulting types. Test their triples with all named second and third minimal banks: **11,859,210** tests. Exactly 111 fail:
- 63 have bank sizes (2,2,2), with first bank {12,51};
- 48 have bank sizes (5,5,5), with first bank {4,6,8,12,24}.

There are no mixed 2/5 exceptions and no failure with a bank of any other size. The latter claim also holds for the ORIGINAL 14,103 banks, not only for inclusion-minimal banks: any failed triple contains a failed triple of independently chosen minimal subbanks. After the above normalization, for each of the 111 failures, fix two minimal banks and compute the largest possible incompatible third bank relative to them. Among the original 14,103 banks, the only superset of the failed third bank inside that largest possible bank IS the original minimal one. This holds on every shore of every failure. Thus the full original bad triples are exactly the 111 listed normalized ones.

The 2-bank family contains the twisted collar already described by Riemann. The 5-bank family is additional and must not be silently folded into the two-complement-word model.

## Physical frozen input and one-spoke unlock

For each failed triple enumerate all source signings of its named banks. There are 4,032 source triples for the two-word case and 48 for the five-word case, modulo the same first-bank normalization. In each case construct the forced exterior on the nine common ports and three private sites, keeping every specified edge and its frozen color. Distinct reduced links cannot specify conflicting colors on a common exterior edge, since the only shared vertices are the three ports of one high side, and those are independent.

Filter out frozen monochromatic triangles in this forced exterior: exactly 2,496 two-word and 18 five-word source triples survive this necessary test. (Additional exterior edges in a real host may impose further restrictions.) **In all 2,514 surviving triples, flipping the frozen color of ANY of the twelve private-site-to-port edges makes the three-star bank intersection nonempty.** Those twelve edges belong to no triangle wholly inside the forced exterior chart. More generally the two-word charts have at least 22 of their 24 specified edges individually repairable while preserving every triangle within the forced exterior; the five-word charts have at least 18 of 21. This is not yet a universal reinsertion proof: an external common neighbor not in the forced chart may prohibit the recoloring. It localizes a movable-edge or fourth-star repair to twelve named private-spoke edges, including the previously missing 5-word shape.

## Standalone replay in JavaScript

The input rows are the eight labeled tip-neighborhood masks (each nine-bit mask gives its neighbors). They can independently be regenerated from Shannon's nine-site atlas by retaining max degree four, exactly two adjacent degree-four sites in the nonisolated degree-four subgraph. The order of their two internal sites can vary.

```js
const H=[[224,192,64,384,384,257,263,27,120],[96,192,192,384,384,257,263,30,120],[224,224,64,384,384,259,263,27,120],[224,96,192,384,384,259,263,29,120],[80,224,192,384,385,258,263,30,120],[240,224,448,384,257,259,7,15,60],[240,160,448,448,257,259,13,15,60],[240,176,448,448,259,259,13,15,60]];
function pop(x){let r=0;while(x){r++;x&=x-1}return r}
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
const words=m=>{let a=[];for(let i=0;i<64;i++)if(m>>BigInt(i)&1n)a.push(i);return a};
const mask=a=>a.reduce((s,x)=>s|1n<<BigInt(x),0n), all=new Set(),record=[];
for(let A of H){let d=A.map(pop),hs=d.map((x,i)=>i).filter(i=>d[i]===4&&d.some((y,j)=>y===4&&(A[i]>>j&1)));
 let [u,v]=hs,I=(1<<u)|(1<<v),O=511^I,g1=d.map((_,i)=>i).filter(i=>(A[u]&O)>>i&1),g2=d.map((_,i)=>i).filter(i=>(A[v]&O)>>i&1),z=d.map((_,i)=>i).find(i=>(O>>i&1)&&!g1.includes(i)&&!g2.includes(i)),E=[];
 for(let i=0;i<9;i++)if(O>>i&1)for(let j=i+1;j<9;j++)if((O>>j&1)&&(A[i]>>j&1))E.push([i,j]);
 for(let p of [...perms(g1).flatMap(a=>perms(g2).map(b=>[...a,...b])),...perms(g2).flatMap(a=>perms(g1).map(b=>[...a,...b]))]){
  let banks=Array(1<<E.length).fill(0n);
  for(let b=0;b<512;b++)if(!(b&I)){let t=p.reduce((s,i,j)=>s|((b>>i&1)<<j),0),base=0,free=0;for(let q=0;q<E.length;q++){let [i,j]=E[q],x=b>>i&1,y=b>>j&1;if(x!==y)free|=1<<q;else if(!x)base|=1<<q}for(let s=free;;s=(s-1)&free){banks[base|s]|=1n<<BigInt(t);if(!s)break}}
  let map=new Map([...p,z].map((v,i)=>[v,i])),e=E.map(([a,b])=>[map.get(a),map.get(b)].sort((a,b)=>a-b));
  for(let s=0;s<banks.length;s++){all.add(banks[s]);let signed=e.map(([a,b],i)=>[a,b,s>>i&1]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);record.push([banks[s],signed])}
 }}
let raw=[...all],min=[];raw.sort((a,b)=>words(a).length-words(b).length);
for(let m of raw)if(!min.some(x=>(m&x)===x))min.push(m);
console.log("raw / distinct / minimal",record.length,raw.length,min.length);
let S=new Set(min.map(String)),P=perms([0,1,2]),per=(x,p)=>p.reduce((a,i,j)=>a|((x>>i&1)<<j),0),orbits=[];
for(let b of min){if(!S.has(String(b)))continue;let w=words(b);orbits.push(w);for(let p of P)for(let q of P)for(let sw of [false,true])for(let flip of [0,63]){let m=0n;for(let x of w){let l=per(x&7,p),h=per(x>>3,q),z=(sw?h+(l<<3):l+(h<<3))^flip;m|=1n<<BigInt(z)}S.delete(String(m))}}
function safe(x,y,c){return c?(x&y)===0:(x|y)===7}
let compat=Array.from({length:64},(_,a)=>Array.from({length:64},(_,b)=>{let m=0n;for(let c=0;c<64;c++)for(let w=1;w<7;w++)if(safe(a&7,b&7,w&1)&&safe(a>>3,c&7,(w>>1)&1)&&safe(b>>3,c>>3,(w>>2)&1)){m|=1n<<BigInt(c);break}return m}));
let W=min.map(words),bad=[],test=0;
for(let A of orbits)for(let B of W){let m=0n;for(let a of A)for(let b of B)m|=compat[a][b];for(let j=0;j<min.length;j++){test++;if(!(m&min[j]))bad.push([A,B,W[j]])}}
let hist={};for(let t of bad){let k=t.map(x=>x.length).sort().join(",");hist[k]=(hist[k]||0)+1}
console.log("orbits / tests / failures",orbits.length,test,bad.length,hist);
let sources=new Map(),wanted=new Set(bad.flat().map(x=>String(mask(x))));
for(let [b,e] of record)if(wanted.has(String(b))){let a=sources.get(String(b))||new Map();a.set(JSON.stringify(e),e);sources.set(String(b),a)}
let total={},safeCounts={},minimum={};
function glue(A,B,C){let m=mask(C);return A.some(a=>B.some(b=>compat[a][b]&m))}
function flipBank(e,f){let m=0n;for(let x=0;x<128;x++)if(e.every(([a,b,k],i)=>((x>>a&1)!==(x>>b&1))||(x>>a&1)!==(k^+(i===f))))m|=1n<<BigInt(x&63);return words(m)}
const maps=[[3,4,5,6,7,8,12],[3,4,5,9,10,11,13],[6,7,8,9,10,11,14]],cache=new Map();
for(let t of bad){let [A,B,C]=t,a0=mask(A),b0=mask(B),c0=mask(C),max=[[],[],[]];
 for(let a=0;a<64;a++)if(!B.some(b=>compat[a][b]&c0))max[0].push(a);
 for(let b=0;b<64;b++)if(!A.some(a=>compat[a][b]&c0))max[1].push(b);
 let m=0n;for(let a of A)for(let b of B)m|=compat[a][b];for(let c=0;c<64;c++)if(!(m>>BigInt(c)&1n))max[2].push(c);
 for(let i=0;i<3;i++){let b=mask(t[i]),g=mask(max[i]),count=raw.filter(x=>(x&b)===b&&!(x&~g)).length;if(count!==1)throw Error("unexpected nonminimal failure");}
 let opts=t.map(w=>[...sources.get(String(mask(w))).values()]);
 for(let a of opts[0])for(let b of opts[1])for(let c of opts[2]){
  let k=A.length,totalE=[a,b,c],M=Array.from({length:15},()=>Array(15).fill(-1));
  total[k]=(total[k]||0)+1;
  for(let v=0;v<3;v++)for(let [i,j,s] of totalE[v])M[maps[v][i]][maps[v][j]]=M[maps[v][j]][maps[v][i]]=s;
  let legal=true;for(let i=3;i<15;i++)for(let j=i+1;j<15;j++)for(let l=j+1;l<15;l++)if(M[i][j]>=0&&M[i][j]===M[i][l]&&M[i][j]===M[j][l])legal=false;
  if(!legal)continue;safeCounts[k]=(safeCounts[k]||0)+1;
  let count=0,zCount=0;
  for(let v=0;v<3;v++){let E=totalE[v],key=JSON.stringify(E),bs=cache.get(key);if(!bs){bs=E.map((_,i)=>flipBank(E,i));cache.set(key,bs)}
   for(let i=0;i<E.length;i++){let tt=t.slice();tt[v]=bs[i];if(!glue(...tt))continue;
    let [p,q,s]=E[i],u=maps[v][p],w=maps[v][q],good=true;
    for(let j=3;j<15;j++)if(j!==u&&j!==w&&M[u][j]===1-s&&M[w][j]===1-s)good=false;
    if(good){count++;if(p===6||q===6)zCount++}
   }
  }
  if(zCount!==12)throw Error("private-spoke unlock failed");
  minimum[k]=Math.min(minimum[k]??99,count);
 }}
console.log({total,safeCounts,minimum});
```

## Archive crosslinks

- [Gaussian Berggren collision torsors](https://github.com/eliottcassidy2000/math/commit/5e43ad0d8f6faf76b630096152f4d5bee7a324a2): complement phase and marked factor choices are separate; here complementary words can be incompatible after a physical triple relabel.
- [Reciprocal Latin chart and 11-to-13 flip substitutions](https://github.com/eliottcassidy2000/math/commit/50aedc50b83db30229c963c5c4fcd3238cd95361): compress visited blocks only after preserving actual marked slot counts, just as each physical three-port group remains named before finite normalization.
- [Golden-shadow norm family](https://github.com/eliottcassidy2000/math/commit/c1e2ba433718c69f44d8b9aa54aa3839f26d1bb6): two algebraic conjugates have a fixed norm, but a scalar norm does not identify their role. This is an analogy to phase pairs, using only the exact quadratic norm identity, not the archive's initial continued-fraction labeling.

Scope: a complete three-bank obstruction classification for the restricted edge-only high-site chart family, and a literal movable private-edge repair target for every allowed source signing. The outside recoloring remains a global step; no general degree-nine or #151 proof claimed.