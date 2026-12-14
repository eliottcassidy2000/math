# Erdős #600: same-order cap-two gain through 22 vertices

**Theorem.** Every cap-one graph on 4 through 22 vertices has a graph on the same number of vertices with strictly more edges and with one or two triangles on each edge. This extends the [order-21 proof](https://github.com/eliottcassidy2000/math/blob/c1139b556c0d187525fd9cae119ad92c084565a3/research/erdos600_same_order_gain_through_twenty_one_contact_matching_20261214.md). The asymptotic [Erdős #600](https://www.erdosproblems.com/600) gap is not proved.

Suppose single insertions are blocked, so nonedges have either zero or at least three common neighbors. The [odd-omission argument for degree ten](https://github.com/eliottcassidy2000/math/blob/20b5e791c0ee025572bee33fc32962e01a259287/research/erdos600_degree_ten_order_twenty_two_odd_omission_hinge_20261214.md) excludes every degree at least ten. All degrees are even. At a degree-eight root write its four link pairs as four coordinates, and pad to 13 exterior vertices with empty words. This note excludes that last high-degree branch.

## Necessary conditions

For each exterior vertex, its contact word contains at most one endpoint per coordinate. Its number of contacts is 0, 3 or 4, because the vertex is a nonneighbor of the root. Each of the four two-bit patterns on any pair of coordinates has at least two occurrences, so the union of the two omission sets has size at most five. Every coordinate has odd omission count: the two endpoint counts are even as their contacts split into page pairs.

A full word has degree four in the page graph, whose edges use exactly one shared contact as their label. If there are \(F\) full words and \(L\) contacts on other words, at least \(\lceil(4F-L)/2\rceil\) edges join full words. The [four-cube bound with multiplicity layers](https://github.com/eliottcassidy2000/each-problem/blob/b2657d66f8228ff07dc6074c1e615a5370cedf3a/erdos-600/exterior-page-graph-and-degree-eight-insertion-obstruction.md) caps that number at \(\lfloor F\log_2 F/2\rfloor\). There must be a full word: otherwise the thirteen words together meet at most 39 two-contact quotas, below 48.

Each specific endpoint occurs at most six times (its degree is at most eight, two of its neighbors being the root and its mate). It occurs at least four times, since it needs two joint occurrences with each endpoint of any other coordinate. Thus each endpoint is low with four or high with six. A low endpoint can occur only in full words: in any other coordinate its four occurrences must already cover two of each bit. At a coordinate with 8, 10 or 12 visits the respective endpoint counts are \((4,4),(4,6),(6,6)\), with the high end fixed to 1 in the middle case. In symmetric coordinates, flip the first full word to zero in the free bits and sort equal-support words by free bits before fixed bits, so this normalization loses no possible assignment.

## Exact replay

The code, adapted from the order-21 replay, leaves 21 labeled supports (seven up to coordinate permutation). The quotas and endpoint laws leave 387,990 endpoint assignments in the stated normalization. Of these, 43 allow a perfect matching for every contact separately. **None** allows the union of those matchings to be triangle-free. Every true cap-one graph would have such a union, since a page edge already has its triangle via the link. This is a simultaneous matching certificate on contact words, not enumeration of graphs on 22 vertices.

With degree eight excluded, the [classification and explicit low-degree repairs](https://github.com/eliottcassidy2000/each-problem/blob/b06eb30a29eb59e9ff62ad3a2485ab76e31b0f84/erdos-600/cap-one-degree-six-doily-insertion-obstruction.md) apply: components of a single-insertion obstruction are isolates, triangles or doilies, for which the same-order edge gains hold for orders at least four.

The [joint-switch legality atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) is used here in its literal marked sense: deciding each local matching is not deciding whether their union is allowed.

~~~javascript
const N=13,P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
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
    if(miss.some(x=>x%2!==N%2||x>5))return;
    if(B.some((b,i)=>A[i]&&i!==0&&b.length!==1&&b.length!==4))return;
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
  const max=Math.min(F,...U[m].map(i=>5-un[i]));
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
  const need=B[15].map(j=>masks.filter(m=>m>>j&1).length);
  if(need.some((n,j)=>n===8&&masks.some(m=>m!==15&&(m>>j&1))))continue;
  const fixed=B[15].reduce((p,j)=>need[j]===10?p|(1<<j):p,0);
  const cap=need.flatMap(n=>n===10?[4,6]:[n/2,n/2]);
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
    if(i===N){if(!deg.some((x,u)=>x!==cap[u])){counts[0]++;pages();}return;}
    const m=masks[i];
    for(let x=0;x<16;x++){
      if((!i&&(x&~fixed))||(m!==15&&(x&fixed&m)!==(fixed&m)))continue;
      if(B[m].some(j=>deg[2*j+(x>>j&1)]>=cap[2*j+(x>>j&1)]))continue;
      if((x&m)!==x||(i&&m===masks[i-1]&&((x&~fixed)*16+(x&fixed))<((words[i-1]&~fixed)*16+(words[i-1]&fixed))))continue;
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

if(labeled!==21||shapes.size!==7||counts.join(",")!=="387990,43,0")
  throw Error(JSON.stringify({labeled,shapes:shapes.size,counts}));
console.log({labeled,shapes:shapes.size,counts});
~~~
