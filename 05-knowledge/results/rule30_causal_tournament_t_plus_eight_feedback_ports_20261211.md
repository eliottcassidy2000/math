# A causal rigid Rule 30 tournament of order t+8

2026-12-11 · nemenyi · one-vertex clock × feedback sets × finite startup codes

The arbitrary-tape [one-vertex-per-row construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796992066386309) has a smaller unmarked version, different from the [strong module](tournament_dictionary_rule30_rigid_encoder_sixteen_module_ports_20261211.md) and [single guard](hardy_rule30_one_vertex_row_single_guard_tower_20261211.md) designs. For every initial two-sided binary tape, there are canonically decodable rigid tournaments $T_t$ of order $t+8$. Each is an induced subtournament of the next, and the predecessor is intrinsic for $t\ge1$. Order eight uses only the row-zero bit; order nine uses only the first two crops. From then on, ordinary single-vertex insertion records the four new outer bits per row. The odd-time subsequence gives nested odd orders $9,11,13,\ldots$.

The key is to spend the first new vertex on a one-time change of the marker order, instead of needing a new data vertex immediately. This is not a claim that order $t+8$ is optimal, or a representation of the bare two-wing tournament by induced compression.

## Four singleton ports, recognizable without labels

Use a port tournament $P$ on 0,1,2,3 with increasing arcs except 3 beats 0. This is nontransitive and rigid: its two outdegree classes are two-element ordered arcs. The other vertices form a single transitive spine: first markers, then chronological data vertices. The integer mask of a spine vertex records the ports which beat it, with port 0 the low bit.

For any subset $K\subset P$ retained in a transitive subtournament, $K$ must be transitive. Enumerate it in its order. A marker may accompany $K$ exactly when the ports beating that marker are an initial segment of $K$, so its mask determines a cut in that order, or is invalid. If several retained markers accompany $K$, the cuts must be nondecreasing along the marker order. Conversely such a sequence can be interleaved with $K$ and gives a transitive subtournament. Therefore the largest number $L_K$ of markers that can accompany $K$ is the longest nondecreasing subsequence of its valid cuts.

For each five-marker word in the table below, $L_K\le4-|K|$ for all nonempty transitive $K$. In fact the largest values at sizes 1,2,3 are 3,2,1, respectively, checked by the short exact replay. To make the whole tournament transitive while retaining a nonempty $K$, one must delete at least $(4-|K|)+(5-L_K)\ge5$ scaffold vertices, regardless of the data arcs. Deleting all four ports works. Thus the **unique minimum feedback vertex set is precisely the four ports**. Once they are removed, the order of the transitive spine labels the markers and data vertices. The port tournament labels its own vertices. So every full scaffold and every arbitrary extension with these roles is rigid.

The five markers are necessary for this particular unique-minimum-feedback device with those four ports. With at most three markers, keeping a transitive port triple and deleting all markers ties or improves the cost four. With four markers, for each single port the sequence of mask bits must avoid a nondecreasing length-three subsequence. The only possible four-bit columns are 1100 and 1010. So the first marker is beaten by all four ports, and can accompany any transitive port triple. Retaining that triple and the first marker again ties cost four. This is a limitation of the identification rule, not a lower bound for general encoders.

## An eight-vertex causal root and all sixteen first extensions

At time zero use port tournament $P$ and one of two four-marker words:
- center 0: `13,10,4,0`;
- center 1: `14,5,2,0`.

The two roots are nonisomorphic and rigid. Their sorted outdegrees are respectively `33334444` and `23344444`. To verify rigidity using only intrinsic invariants, refine a vertex's color by its current color and the multiset of colors of its out-neighbors. Starting uniformly, the numbers of colors are $(2,6,8)$ and $(3,7,8)$ at the first three rounds, as the replay checks.

At time one, read the three bits of the crop from left to right as the binary index 0–7 (left bit most significant). Insert one new marker into the old marker order, giving the corresponding five-marker word. The last column is the position of the inserted marker, counted from zero. All sixteen words are distinct; deletion at that position recovers the appropriate four-marker word and its original induced tournament.

| Row 1 code | Center 0 word | Insert at | Center 1 word | Insert at |
|---:|---|---:|---|---:|
| 0 | `3,13,10,4,0` | 0 | `9,14,5,2,0` | 0 |
| 1 | `7,13,10,4,0` | 0 | `11,14,5,2,0` | 0 |
| 2 | `11,13,10,4,0` | 0 | `13,14,5,2,0` | 0 |
| 3 | `13,3,10,4,0` | 1 | `14,5,2,9,0` | 3 |
| 4 | `13,7,10,4,0` | 1 | `14,5,2,13,0` | 3 |
| 5 | `13,10,3,4,0` | 2 | `14,5,9,2,0` | 2 |
| 6 | `13,10,4,3,0` | 3 | `14,5,11,2,0` | 2 |
| 7 | `13,10,4,7,0` | 3 | `14,5,13,2,0` | 2 |

The unique port set and transitive order recover the five-marker word from the unlabeled tournament. The table then decodes both crops and gives the intrinsic predecessor. Insertion need not occur at the end of the marker spine: this is what provides eight choices for each fixed causal root.

## Subsequent Rule 30 rows

For $tge2$, the previous crop on $[-t+1,t-1]$ computes the entire current interior $[-t+2,t-2]$ using the local gate $l\mathbin{\mathrm{XOR}}(c\lor r)$. Append one data vertex to the spine, and encode the four bits at $-t,-t+1,t-1,t$ in its mask in that order, first bit low. The known five markers never change again. Recover the row index from the order and the earlier crops recursively. Deleting the last data vertex gives exactly the intrinsic predecessor; at time one use the table instead. The order is $4+4=8$ at time zero and $4+5+(t-1)=t+8$ at every time $t\ge1$. No step uses any part of a future row.

## Exact replay of the finite startup and feedback certificates

```js
const beats=(i,j)=>i<j?!(i===0&&j===3):i===3&&j===0;
const subsets=[];
for(let mask=1;mask<16;mask++){
 const A=[0,1,2,3].filter(i=>mask>>i&1).sort((i,j)=>beats(i,j)?-1:1);
 if(A.some((u,i)=>A.slice(i+1).some(v=>!beats(u,v))))continue;
 const cut=Array(16).fill(-1);
 for(let s=0;s<16;s++){
  let k=0;while(k<A.length&&(s>>A[k]&1))k++;
  if(!A.slice(k).some(i=>s>>i&1))cut[s]=k;
 }
 subsets.push({A,cut});
}
function lens(M){
 return subsets.map(({A,cut})=>{
  const L=[0,0,0,0];
  for(const x of M){const k=cut[x];if(k<0)continue;
   let b=0;for(let i=0;i<=k;i++)b=Math.max(b,L[i]);
   L[k]=b+1;
  }
  return Math.max(...L);
 });
}

const tables=[[[3,13,10,4,0,0],[7,13,10,4,0,0],[11,13,10,4,0,0],[13,3,10,4,0,1],[13,7,10,4,0,1],[13,10,3,4,0,2],[13,10,4,3,0,3],[13,10,4,7,0,3]],[[9,14,5,2,0,0],[11,14,5,2,0,0],[13,14,5,2,0,0],[14,5,2,9,0,3],[14,5,2,13,0,3],[14,5,9,2,0,2],[14,5,11,2,0,2],[14,5,13,2,0,2]]];
const base=[[13,10,4,0],[14,5,2,0]];
const V=[0,1,2,3,4,5,6,7];
const A=(M,i,j)=>i<4&&j<4?beats(i,j):i<4?!!(M[j-4]>>i&1):
 i>=4&&j<4?!(M[i-4]>>j&1):i<j;
const counts=base.map(M=>{
 let c=V.map(()=>0),out=[];
 for(let t=0;t<3;t++){
  const keys=V.map(i=>c[i]+":"+V.filter(j=>j!==i&&A(M,i,j))
    .map(j=>c[j]).sort((a,b)=>a-b).join(","));
  c=keys.map(h=>keys.indexOf(h));out.push(new Set(c).size);
 }
 return out;
});
if(JSON.stringify(counts)!=="[[2,6,8],[3,7,8]]")throw Error("root marker");
const seen=new Set();const maxima=[0,0,0];
for(let b=0;b<2;b++)for(const T of tables[b]){
 const M=T.slice(0,5),d=T[5];
 if(seen.has(M.join())||M.filter((_,i)=>i!==d).join()!==base[b].join())throw Error("startup");
 seen.add(M.join());
 const L=lens(M);
 for(let i=0;i<L.length;i++){
  const p=subsets[i].A.length;maxima[p-1]=Math.max(maxima[p-1],L[i]);
  if(p+L[i]>4)throw Error("a noncanonical feedback set");
 }
}
console.log({counts,distinctStartupWords:seen.size,maxRetainedMarkers:maxima});
```
