# Crown lifts: closed-walk spectra first lose global alignment at six fibers

A cap-one base graph B has each edge in a unique triangle. Fix t≥3 and place t sites over each old vertex. Replace each old edge uv by the complete bipartite block minus a perfect matching P_uv. Impose P_vu=P_uv^−1. A pagewise crown means all three matchings around a base triangle compose to the identity. Every retained edge then has exactly t−2 pages, and these are all its pages. This is a fixed-host construction for Erdős #600, not a comparison of unrestricted extremizers.

The [page completion rule](https://github.com/eliottcassidy2000/math/blob/75e0036ef1e8585593b146a45a2dffc820a3ae14/research/erdos600_crown_sharp_completion_threshold_all_caps_20261214.md) is local. [Filling the old triangle relations](https://github.com/eliottcassidy2000/each-problem/blob/66887bd87ff786380d59cf77a18f04fcbf3f72bd/erdos-600/crown-page-holonomy-exact-counts.md) gives a free return group: discard one edge per page, and set a spanning forest to identity by changing fiber labels. The remaining edges give independent permutations; the discarded edges are reconstructed by the two retained edges of their own pages. No path is broken since every discarded edge can be replaced by its page's other two retained edges. The rank is |E|−T−|V|+c, with T pages and c components. It is 4 for the nine-site rook host, 16 for the 15-site Petersen/KG(6,2) host, and 64 for the 27-line host.

## What the spectral read does and does not measure

For a specified closed base walk w of length j, let h_w be the resulting permutation along the removed matchings. Let F_w be the number of walks upstairs projecting to w and ending at their initial lifted site. The block for a retained edge is J−P, where J is all ones. Constants and zero-sum vectors split that block: it acts by t−1 on constants and by −P on zero-sum vectors. Thus
```
F_w = (t−1)^j + (−1)^j (Fix(h_w)−1).
```
In particular a bank with trivial global alignment cannot imitate a genuinely twisted bank on all marked walks. But even the entire bank of marked walks only gives the permutation character, not the fiber matching up to simultaneous relabeling.

## First failure, in degree six, and a genuinely non-isomorphic pair

Let U=F₂². Use two of the independent return loops to generate U and make the rest trivial. Compare two six-site U-actions:
- X = the regular four-site action plus two fixed sites;
- Y = the three two-site quotient actions, for the three distinct kernels of nonzero linear functions U→F₂.

The identity fixes six in each. Any nonidentity fixes two in each: on X just the fixed sites, on Y just the two sites of the unique quotient whose kernel contains it. Nevertheless simultaneous fixed-point counts for the two generators are two and zero. All marked walk counts agree, and summing over base walks yields equal ordinary graph traces of every length, hence cospectral graphs. This is also the Fano point-versus-line construction restricted to an elementary abelian subgroup, with a common fixed site removed. Padding by fixed sites gives the same failure for every t≥6.

The nine-site rook base gives a pair of unmarked 54-vertex, 540-edge cap-four graphs. The fiber partition is intrinsic: two different sites of the same fiber have exactly 4(t−2)=16 common neighbors, while sites in different fibers have at most 2(t−1)=10, since distinct rook vertices share at most two base neighbors. In the recovered fiber picture the missing matchings define an ordinary t-fold cover of the rook graph. Its components correspond to the return group's orbits: degrees of the components are (4,1,1) versus (2,2,2). This does not depend on choosing base labels, so the two unmarked graphs are not isomorphic. A two-loop simultaneous fixed read sees the distinction on the same fiber even though no single word does.

Conversely for t≤5 the marked closed-walk read determines the crown over the fixed connected base, up to one independent label change per fiber. Indeed identical fixed-point counts imply equal kernels, since a permutation acts trivially iff all t sites are fixed. Pass to the common faithful finite quotient inside S_t≤S₅. The following finite certificate checks that no subgroup of S₅ has two different U-sets of total degree ≤5 with the same fixed-point function. A U-set decomposes uniquely into U/H orbits, one orbit type per conjugacy class of stabilizer H. The orbit character at u is |{z:z⁻¹uz∈H}|/|H|. Enumerate these types and their multisets, using only those of total size at most five. This checks 156 subgroups and 3,021 actions including empty actions, with no collisions. It concerns the marked read, not ordinary cospectrality of arbitrary cap-two graphs.

## Relevance to the archive

The [tournament six-bit seam](https://github.com/eliottcassidy2000/math/blob/cb0bce5556561d0ee35af2615ba93dd8c8f4e979/05-knowledge/results/nemenyi_seam_64_tilings_cubic_4_in_27_catalan_20261212.md) has 64 states; the old-page host here has 64 independent return *positions*. Restricting each position to an involution does make an explicit 64-bit assignment bank, but there is no identification of those assignments with the 64 tournament states. The actual transferable mechanism is stronger: the difference between a cyclic read and a simultaneous multi-return read persists even when every word in the return operators is allowed. This isolates character data from subgroup marks within a graph-geometric page model.

## Standalone replay

```js
const n=9,r=6,edges=[],T=[];
const b=(u,v)=>u!==v&&(Math.floor(u/3)===Math.floor(v/3)||u%3===v%3);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(b(i,j)){edges.push([i,j]);for(let k=j+1;k<n;k++)if(b(i,k)&&b(j,k))T.push([i,j,k]);}
const key=(u,v)=>Math.min(u,v)+','+Math.max(u,v);
const rem=new Set(T.map(([a,_,c])=>key(a,c)));
const root=Array.from({length:n},(_,i)=>i),find=i=>root[i]===i?i:(root[i]=find(root[i]));
const g=new Map(), free=[];for(const [a,c] of edges)if(!rem.has(key(a,c))){
 const x=find(a),y=find(c);if(x===y)free.push([a,c]);else root[x]=y;
 g.set(key(a,c),0);
}
if(free.length!==4)throw Error('wrong rank');
free.slice(0,2).forEach(([u,v],i)=>g.set(key(u,v),1<<i));
for(const [a,b,c] of T)g.set(key(a,c),g.get(key(a,b))^g.get(key(b,c)));
const perm=[(h,x)=>x>=4?x:x^h,(h,x)=>x^([h&1,(h>>1)&1,(h&1)^((h>>1)&1)][x>>1])];
const results=[];
for(const f of perm){
 const A=Array.from({length:n*r},()=>new Uint8Array(n*r));
 for(const [u,v] of edges)for(let x=0;x<r;x++)for(let y=0;y<r;y++)if(y!==f(g.get(key(u,v)),x))A[r*u+x][r*v+y]=A[r*v+y][r*u+x]=1;
 let e=0,C=[0,0];
 for(let i=0;i<n*r;i++)for(let j=i+1;j<n*r;j++){
  const c=A[i].reduce((s,x,k)=>s+x*A[j][k],0);
  if((c>=16)!==(Math.floor(i/r)===Math.floor(j/r)))throw Error('fiber');
  if(A[i][j]){e++;if(c!==4)throw Error('page');}
 }
 const fix=Array.from({length:4},(_,h)=>[0,1,2,3,4,5].filter(x=>f(h,x)===x).length);
 const joint=[0,1,2,3,4,5].filter(x=>f(1,x)===x&&f(2,x)===x).length;
 if(e!==540||fix.join()!=='6,2,2,2')throw Error('edge/character');
 results.push({e,fix,joint});
}
if(results[0].joint!==2||results[1].joint!==0)throw Error('not separated');
console.log(results);
```

```js
const E=[];
function perm(a,l){if(!l){E.push(a);return;}for(let i=0;i<5;i++)if(l>>i&1)perm([...a,i],l^(1<<i));}
perm([],31);
const N=E.length,idx=new Map(E.map((p,i)=>[p.join(""),i]));
const P=E.map(a=>E.map(b=>idx.get(b.map(x=>a[x]).join("")))),inv=P.map(r=>r.indexOf(0));
const bits=E.map((_,i)=>1n<<BigInt(i));
const mask=G=>G.reduce((m,x)=>m|bits[x],0n);
function enlarge(G,g){
 const L=[...G,g], seen=new Set(L);
 for(let i=0;i<L.length;i++)for(const z of G){
  const y=P[L[i]][P[g][z]];if(!seen.has(y)){seen.add(y);L.push(y);}
 }
 return L;
}
const all=[[0]],masks=[1n],known=new Set(masks);
for(let i=0;i<all.length;i++)for(let g=1;g<N;g++)if(!(masks[i]&bits[g])){
 const H=enlarge(all[i],g),K=mask(H);
 if(!known.has(K)){known.add(K);all.push(H);masks.push(K);}
}
let checks=0;
for(let i=0;i<all.length;i++){
 const G=all[i],M=masks[i],types=[],prior=new Set();
 for(let j=0;j<all.length;j++){
  const H=all[j],K=masks[j],d=G.length/H.length;
  if(d>5||!Number.isInteger(d)||(M&K)!==K||prior.has(K))continue;
  for(const z of G)prior.add(H.reduce((m,h)=>m|bits[P[z][P[h][inv[z]]]],0n));
  const ch=G.map(u=>G.filter(z=>Boolean(K&bits[P[inv[z]][P[u][z]]])).length/H.length);
  types.push([d,ch]);
 }
 const read=new Set();
 function walk(at,left,a){
  const key=a.join(",");if(read.has(key))throw Error("collision");read.add(key);checks++;
  for(let k=at;k<types.length;k++){
   const [d,h]=types[k];if(d<=left)walk(k,left-d,a.map((x,s)=>x+h[s]));
  }
 }
 walk(0,5,G.map(()=>0));
}
if(all.length!==156||checks!==3021)throw Error("coverage");
```
