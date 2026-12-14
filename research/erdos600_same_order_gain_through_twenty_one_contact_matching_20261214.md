# Same-order edge gain at cap two through 21 vertices

**Theorem.** Any graph on 4 through 21 vertices with exactly one triangle on every edge can be replaced, at the same order, by a graph with more edges and one or two triangles on every edge. This is a finite-order result for Erdős #600, not its asymptotic gap. It extends the [order-20 theorem](https://github.com/eliottcassidy2000/math/blob/88b76f014f4725d57537e571b77a88244b754a7b/research/weil_erdos600_same_order_gain_through_twenty_20261214.md).

Use the [exterior-page graph](https://github.com/eliottcassidy2000/each-problem/blob/b2657d66f8228ff07dc6074c1e615a5370cedf3a/erdos-600/exterior-page-graph-and-degree-eight-insertion-obstruction.md). In any single-edge insertion obstruction, the neighbors of a vertex of even degree d=2k form k matched pairs. Each exterior vertex has a word with at most one marked contact per pair. Every two specified contacts from distinct pairs must occur together in at least two exterior words, since the link vertices already share the marked vertex. Each individual contact occurs evenly often. Two exterior vertices can be joined by a marked page edge only when their words share exactly one contact. Edges for a given contact form a perfect matching on its word occurrences; the union of those matchings is triangle-free. These are necessary conditions, so disproving their joint feasibility suffices. Padding the exterior by isolates preserves all conditions.

## Degree ten is impossible by a two-step bound

For degree at least twelve and order at most 21 the exterior bound d(d−2)≤((m−2)/2) floor(m²/4) fails (m≤8). For degree ten take m=10 after padding. Each coordinate is absent evenly often, and any two coordinates are absent, in union, at most twice. Thus either all ten words are full, or exactly two words are incomplete: every nonempty missing-coordinate occurrence set has size two and any two such sets coincide.

On full words of k=5 bits, page neighbors must differ in four bits. The five permissible masks are J+e_i, where J is the all-ones vector. For distinct words there are at most two shared possible neighbor words: their difference must be e_i+e_j, which specifies the unordered pair of moves uniquely. For equal words there is no common neighbor vertex: at that neighbor the shared contact would have to be the same, contrary to its matching. For distinct words the same matching rule bounds common neighbor vertices by their possible words. So the full-word graph has common-neighbor number at most two, and has zero on adjacent pairs. With F full vertices and E full–full edges, its two-step count is therefore at most 2(binomial(F,2)−E).

If F=10 all full vertices have degree five, hence E=25; their two-step count is 100, exceeding the upper bound 40. If F=8 the two incomplete vertices have at most four contacts each, so E≥(40−8)/2=16. The average full-word degree is at least four, so the two-step count is at least 8·6=48 by convexity, exceeding the upper bound 24. Thus degree ten requires order at least 22.

## Degree eight: 32 supports, then a simultaneous matching check

Take m=12 after padding. Enumerate the multisets of missing-coordinate masks. Each coordinate is missing evenly often; for each pair the union of their missing positions has size at most four. If there are F full words and a total of L contacts in incomplete words, at least ceil((4F−L)/2) full–full edges are required. Such edges go between words whose bits differ in three positions, giving a four-cube, with a matching between any two classes. As in the exterior-page proof, the induced cube bound, applied in multiplicity layers, gives at most floor(F log₂(F)/2) full–full edges. These tests leave 239 labeled support multisets, or 32 up to coordinate permutations.

For each support multiset, fix one full word to 0000 by flipping link pairs independently, and enumerate the bits, sorting words of equal support. Count each of the four two-bit patterns for each pair of coordinates, requiring at least two occurrences, and require even contact counts. There are 8,618 such assignments. Of these, just three permit a perfect matching for *each* contact separately. All three come from six full words and six incomplete words, in three groups of two words omitting one coordinate each. None permits a triangle-free union of those matchings. Thus degree eight also cannot obstruct insertion at order at most 21.

With maximum degree six, the [doily classification and repair](https://github.com/eliottcassidy2000/each-problem/blob/b06eb30a29eb59e9ff62ad3a2485ab76e31b0f84/erdos-600/cap-one-degree-six-doily-insertion-obstruction.md) apply componentwise: the only connected insertion obstructions are an isolate, a triangle, or the doily, and the cited replacements handle disjoint unions at order at least four. This concludes the finite same-order result.

## Reproduction

This checks only the necessary contact-word conditions; it never enumerates graphs on 21 vertices. The three individual-matching survivors fail exactly at joint gluing. This is another instance of the [coherence versus cost register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md): local compatible pairings need not admit a compatible union.

~~~js
const N=12,P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const B=Array.from({length:16},(_,i)=>[0,1,2,3].filter(j=>i>>j&1));
const U=B.map((_,m)=>P.flatMap(([a,b],i)=>m&((1<<a)|(1<<b))?[i]:[]));
const perms=[];
function perm(X,Y){if(!Y.length)perms.push(X);
  else for(const y of Y)perm([...X,y],Y.filter(z=>z!==y));}
perm([],[0,1,2,3]);
const A=new Uint8Array(16),miss=new Uint8Array(4),un=new Uint8Array(6);
const shapes=new Map();
let labeled=0;
function supports(m,F,loss){
  if(m===16){
    if(miss.some(x=>x%2))return;
    const L=4*(N-F)-loss;
    if(F&&Math.ceil((4*F-L)/2)>Math.floor(F*Math.log2(F)/2))return;
    A[0]=F;labeled++;
    let key=null;
    for(const p of perms){
      const T=new Uint8Array(16);
      for(let i=0;i<16;i++)T[B[i].reduce((u,j)=>u|(1<<p[j]),0)]=A[i];
      const q=T.join(",");if(key===null||q<key)key=q;
    }
    if(!shapes.has(key))shapes.set(key,Array.from(A).reverse());
    return;
  }
  const max=Math.min(F,...U[m].map(i=>4-un[i]));
  for(let a=0;a<=max;a++){
    A[m]=a;
    if(a){for(const i of B[m])miss[i]++;for(const i of U[m])un[i]++;}
    supports(m+1,F-a,loss+a*B[m].length);
  }
  for(const i of B[m])miss[i]-=max;for(const i of U[m])un[i]-=max;
}
supports(1,N,0);
const counts=[0,0,0];
const low=X=>X&-X, index=x=>31-Math.clz32(x);
for(const M of shapes.values()){
  const masks=[];
  for(let m=15;m>=0;m--)for(let j=0;j<M[m];j++)masks.push(m);
  if(masks[0]!==15)throw Error("needs a full word");
  const words=[],deg=new Uint8Array(8),cnt=new Uint8Array(24);
  const pairmask=P.map(([a,b])=>(1<<a)|(1<<b));
  const left=Array.from({length:N+1},()=>new Uint8Array(6));
  for(let i=N-1;i>=0;i--)for(let j=0;j<6;j++)
    left[i][j]=left[i+1][j]+Number((masks[i]&pairmask[j])===pairmask[j]);
  function pages(){
    const adj=Array(N).fill(0),links=Array(8).fill(0),moves=Array(N).fill(0);
    for(let i=0;i<N;i++)for(const k of B[masks[i]])links[2*k+(words[i]>>k&1)]|=1<<i;
    for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
      const x=masks[i]&masks[j]&~(words[i]^words[j]);
      if(x&&x===low(x)){moves[i]|=1<<j;moves[j]|=1<<i;}
    }
    const opts=[];
    for(const R of links){
      const r=[];
      function mat(X,path){
        if(!X){r.push(path);return;}
        const a=index(low(X));X^=1<<a;
        for(let Y=moves[a]&X;Y;Y&=Y-1){
          const y=low(Y);mat(X^y,[...path,[a,index(y)]]);
        }
      }
      mat(R,[]);if(!r.length)return;opts.push(r);
    }
    counts[1]++;opts.sort((a,b)=>a.length-b.length);
    function graph(k){
      if(k===8)return true;
      for(const e of opts[k]){
        let ok=true;const added=[];
        for(const [i,j] of e){
          if(adj[i]&adj[j]){ok=false;break;}
          adj[i]|=1<<j;adj[j]|=1<<i;added.push([i,j]);
        }
        if(ok&&graph(k+1))return true;
        for(const [i,j] of added){adj[i]^=1<<j;adj[j]^=1<<i;}
      }
      return false;
    }
    if(graph(0))counts[2]++;
  }
  function signs(i){
    if(i===N){if(!deg.some(x=>x%2)){counts[0]++;pages();}return;}
    const m=masks[i];
    for(let x=0;x<(i===0?1:16);x++){
      if((x&m)!==x||(i&&m===masks[i-1]&&x<words[i-1]))continue;
      const ix=[];
      for(let j=0;j<6;j++)if((m&pairmask[j])===pairmask[j]){
        const [a,b]=P[j],u=4*j+2*(x>>a&1)+(x>>b&1);
        cnt[u]++;ix.push(u);
      }
      let ok=true;
      for(let j=0;j<6;j++){
        let need=0;
        for(let k=0;k<4;k++)need+=Math.max(0,2-cnt[4*j+k]);
        if(need>left[i+1][j]){ok=false;break;}
      }
      if(ok){
        words.push(x);for(const j of B[m])deg[2*j+(x>>j&1)]++;
        signs(i+1);
        for(const j of B[m])deg[2*j+(x>>j&1)]--;words.pop();
      }
      for(const u of ix)cnt[u]--;
    }
  }
  signs(0);
}
if(labeled!==239||shapes.size!==32||counts.join(",")!=="8618,3,0")
  throw Error(JSON.stringify({labeled,shapes:shapes.size,counts}));
~~~
