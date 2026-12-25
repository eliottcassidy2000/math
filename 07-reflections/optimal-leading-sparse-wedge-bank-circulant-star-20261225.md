# Sharp leading constant for sparse adversarial wedge reconstruction

Extends the [S320 two-slot wedge cut-code theorem](https://github.com/eliottcassidy2000/each-problem/commit/a10dd9d5ab8771ab25f50a0d421cdeda7a037790). A queried named wedge measures an XOR of two orientation bits up to a known constant. Thus the query graph is a spanning subgraph of the triangular graph L(K_n); its minimum cut is exactly the code distance, up to simultaneous converse.

**Theorem.** For fixed odd h=2e+1>=3 and n>=ceil(3h/2), there is a no-repeat deterministic wedge bank correcting e adversarial errors, with
```
(h/2) binom(n,2) + O_h(n)
```
reads. The leading coefficient h/2 is sharp by the degree lower bound. More generally it corrects any mixed e' errors and s erasures with 2e'+s<h. No claim about the optimal linear term.

## Construction

Retain the S320 core: h hub sites A, m=n-h other sites C, with core pair vertices (a,c). At each c install the K_h on its core pairs, and between consecutive c install the same-hub matching. Minimum cut >=h follows by counting split columns: at least two split columns contribute 2(h-1)>=h; one split column contributes h-1 plus at least one matching edge; no split columns gives h matching edges. Attach each hub-only pair to h distinct core vertices incident to one of its two sites (2m>=h possibilities).

Assign each nonhub pair to its smaller endpoint c. Its assigned group is a star clique in L(K_n). Instead of small batches, take the largest even sublist of size g; if g<h+1 take g=0. On that list install the h-regular circulant with offsets ±1,...,±(h-1)/2 and g/2. These are all literal wedges. It is connected and vertex-transitive, hence has edge connectivity h by the standard atom lemma below. Attach h distinct members of the circulant to h distinct core pairs at c. Each leftover pair attaches to all h core pairs at c.

Every cut either splits the core, splits a circulant, or separates an entire circulant or leftover from an intact core. Each case exposes at least h queries. Singleton tests prove the degree lower bound; e bad bits cannot flip a majority of h edge-disjoint anchor-to-target paths. No-repeat and locality are built into the construction.

For size q at c, the nonhub-group cost is hg/2+h 1_{g>0}+h(q-g). The extra above hq/2 is h 1_{g>0}+h(q-g)/2. There is at most one leftover per large group and only O_h(1) small groups with q<=h< n. Thus total excess is O_h(n), and the core and hub-only overhead are also O_h(n). The ratio to the necessary ceil(h binom(n,2)/2) tends to one.

## Atom lemma (self-contained)

For a connected d-regular vertex-transitive finite graph, let A be the smallest side of a minimum nontrivial edge cut, so |A|<=N/2. For distinct translates A,B that intersect, union is proper and cut submodularity gives cut(A intersect B)+cut(A union B)<=2 minimum. Both must be minimum cuts, contradicting minimal |A|. Therefore translates partition the graph. Vertex transitivity makes the automorphisms preserving A transitive on A. Every vertex in A has the same internal degree l<=|A|-1, with d-l>=1 by connectivity. Write a=|A|. The cut size a(d-l) is >=d if a>=d, and if 1<=a<=d it is >=a(d-a+1)>=d. Singleton cut attains d. This is the edge-atom argument in [Watkins, Connectivity of transitive graphs (1970)](https://doi.org/10.1016/S0021-9800(70)80005-9); no Hamilton decomposition is needed.

## Exact independent checks

Stoer–Wagner integer mincut checked all query graphs for h=3,5,7 and ceil(3h/2)<=n<=17. Every cut equals h. At n=100 the (query count, degree lower bound) is respectively (7929,7425), (13225,12375), (18557,17325). At n=17 counts are 273,465,693.

```js
function construct(n,h){
 if(h<3||h%2===0||n<Math.ceil(3*h/2))throw Error("range");
 let V=[],id=new Map;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){id.set(i+","+j,V.length);V.push([i,j])}
 const idx=(a,b)=>id.get(Math.min(a,b)+","+Math.max(a,b)),E=new Set;
 function add(a,b){if(a===b||!V[a].some(x=>V[b].includes(x)))throw Error("non-wedge");let key=Math.min(a,b)+","+Math.max(a,b);if(E.has(key))throw Error("duplicate");E.add(key)}
 for(let c=h;c<n;c++){for(let a=0;a<h;a++)for(let b=a+1;b<h;b++)add(idx(a,c),idx(b,c));if(c>h)for(let a=0;a<h;a++)add(idx(a,c-1),idx(a,c))}
 for(let a=0;a<h;a++)for(let b=a+1;b<h;b++){let S=[];for(let c=h;c<n;c++)S.push(idx(a,c),idx(b,c));for(let x of S.slice(0,h))add(idx(a,b),x)}
 for(let c=h;c<n;c++){let S=[];for(let d=c+1;d<n;d++)S.push(idx(c,d));let g=S.length-(S.length%2);
 if(g<h+1)g=0;
 if(g){for(let i=0;i<g;i++){for(let delta=1;delta<=(h-1)/2;delta++)add(S[i],S[(i+delta)%g]);if(i<g/2)add(S[i],S[i+g/2])}for(let i=0;i<h;i++)add(S[i],idx(i,c))}
 for(let i=g;i<S.length;i++)for(let a=0;a<h;a++)add(S[i],idx(a,c));
 }
 return [V,E]
}
function mincut(N,E){let A=Array.from({length:N},()=>new Int32Array(N));for(let s of E){let [a,b]=s.split(",").map(Number);A[a][b]=A[b][a]=1}
 let active=Array.from({length:N},(_,i)=>i),best=Infinity;
 while(active.length>1){let w=new Int32Array(N),seen=new Uint8Array(N),prev=-1;
 for(let i=0;i<active.length;i++){let v=-1;for(let a of active)if(!seen[a]&&(v<0||w[a]>w[v]))v=a;
 if(i===active.length-1){best=Math.min(best,w[v]);for(let a of active)if(a!==prev&&a!==v){A[a][prev]+=A[a][v];A[prev][a]=A[a][prev]}active=active.filter(a=>a!==v);break}
 seen[v]=1;for(let a of active)if(!seen[a])w[a]+=A[v][a];prev=v;
 }
 }
 return best;
}
for (let h of [3,5,7]) for(let n=Math.ceil(3*h/2);n<=17;n++){
 let [V,E]=construct(n,h); if(mincut(V.length,E)!==h) throw Error("cut");
}
for(let h of [3,5,7]){let [V,E]=construct(100,h); console.log(h,E.size,Math.ceil(h*V.length/2));}
```

## Structural dictionary

The [July dilation group action](https://github.com/eliottcassidy2000/math/commit/17edc7fc8bd3e0c14d8621d2cf88096eee216da7) keeps group shifts on named coordinates. Here cyclic shifts create a local optimal-degree cut protection on each star; this is literal symmetry, not a claim that the tournament itself is a Cayley object. [March difference-set criterion](https://github.com/eliottcassidy2000/math/commit/0cbd63cc42568f602239e53931dad4f7b87d43be) warns not to replace local wedge names with the abstract graph spectrum. [One-wasted-edit cone transfer](https://github.com/eliottcassidy2000/math/commit/c5a16c7ef4b2a4053bc162f7e8789616ab935685) shares the principle of protecting a named interface from a fixed total edit budget; the preserved invariant there is path H1, whereas here it is unique binary decoding. The [adaptive two-stream observer](https://github.com/eliottcassidy2000/each-problem/commit/3455bd8d90f721e5c85503f11caf45ed47906056) has a probabilistic budget but not a freely selectable query graph; this proof does not imply that physical Collatz states admit all these queries.
