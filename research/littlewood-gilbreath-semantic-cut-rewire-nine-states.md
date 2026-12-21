# Real arithmetic cut: 13 old states, 11 merge states, 9 fresh states

[Shannon's conflict graph](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md) measures what happens when the existing states of a language cut are identified. [Fermat's old-port test](https://github.com/eliottcassidy2000/math/blob/753294bb30f9403920e07bcf200b3750b28df3c2/research/fermat-gilbreath-minimum-live-port-basis-at-language-cuts.md) measures deletion. There is a third cost: build a fresh set of cut states and rewire prefixes and suffixes. A cut state represents a Cartesian rectangle, so this last cost is the Boolean rectangle-cover number, not the chromatic number of the conflict graph.

## Exact 2,909-wheel fixture

Take Shannon's ranks 776446..776457 and the depth-eight cut after two output cells. The listed 13 left and 9 right mask profiles induce the following row masks for compatibility (bit j corresponds to right profile j, both zero based):
```
253,367,287,19,15,511,264,36,391,1,12,12,257
```
Using profiles rather than full words does not change a minimum cover: restrict to one representative of each type for the lower bound, and expand any rectangle to all the words of its types for the upper bound. There are 52 accepted pairs of types; the unreduced fixture has 54 distinct output words.

* **Fresh states: exactly 9.** One state per right profile gives a cover. The following nine accepted pairs are a fooling set: for any two, at least one cross-pair is missing, so no valid rectangle can cover both.
```
0:4 1:6 2:1 6:3 7:5 8:7 9:0 10:2 12:8
```
* **Existing states, deletions only: exactly 13.** Each of states 0 through 12 has a pair whose original mask intersection is exactly that singleton. State 13 is not needed; every compatible pair still intersects at least one of 0 through 12.
* **Existing states, merges with deletions allowed: exactly 11.** The nonconflicts are only the three pairs (5,6), (8,13), (10,12). Merge all three. This partition is the coarsest safe partition and every one of its 11 blocks is required by at least one accepted pair whose only surviving block is that one. Any finer safe scheme, including one which also deletes states, uses at least one state inside each such block.

The optimum is local to this cut. Building a fresh cut state replaces its incidences on both shores. It is not equivalent to deleting tenable paths or identifying their current vertices. There is no lower global sieve cutoff here.

## Why the gap can be logarithmic versus linear

The [crown graph](https://pure.mpg.de/rest/items/item_2388472_4/component/file_2388471/content) is the support of the n by n matrix whose entries are 1 exactly when i differs from j. It arises in a formal positive fixed-sum fold. Choose a positive monotone triple a<b<c, a+b+c=60n, discard b=20n, and retain output labels (x,y)=(b-a,c-b) in {6,12,...,6n} squared. Then b=20n+(x-y)/3. The uniquely determined triple for each allowed pair before discarding the midpoint has positive even entries (a>=14n). Discarding the midpoint removes exactly x=y. This is an output-filtered arithmetic family, not a claim about consecutive primes.

In the row-by-row realization of this cut, the conflict graph is K_n: merging states i and j accepts the missing pair (i,i), and deleting any row star loses its row. For a fresh realization, the exact minimum is the first t with binom(t,floor(t/2))>=n. Given a t-rectangle cover, assign index i the subset C_i of rectangles whose left shore contains i. No rectangle can also contain i on its right shore. Both directed off-diagonal pairs force C_i and C_j to be incomparable. Sperner's bound follows by counting the permutation chains through these subsets: the sum of 1/binom(t,|C_i|) is at most one. Conversely use distinct middle-layer subsets as the codes, with a rectangle at each coordinate joining left codes that contain that coordinate to right codes that exclude it. This attains the bound. If instead every accepted pair must have exactly one path, the real-rank bound on J-I gives n cut states again. So path multiplicity can enable compression rather than merely indicate waste.

## Direct fixture verification

```js
const A=[8309,10519,2583,515,11,3959,2064,128,5124,1,8,20,2049];
const B=[1537,1026,4300,8216,608,8608,288,1088,6144];
const F=[[0,4],[1,6],[2,1],[6,3],[7,5],[8,7],[9,0],[10,2],[12,8]];
const G=[1,2,4,8,16,128,512,2048,96,8448,5120];
const ok=(i,j)=>!!(A[i]&B[j]);
for(let i=0;i<F.length;i++){
 const [u,v]=F[i];if(!ok(u,v))throw Error("missing fooling witness");
 for(let j=0;j<i;j++){const [w,z]=F[j];if(ok(u,z)&&ok(w,v))throw Error("cross-splice");}
}
const single=new Set(), forced=new Set();
for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++){
 const z=A[i]&B[j];
 if(z&&(z&(z-1))===0)single.add(z);
 if(z&&!(z&8191))throw Error("state 13 needed");
 if(z){let live=G.filter(g=>(g&A[i])&&(g&B[j]));if(live.length===1)forced.add(live[0]);}
 else for(const g of G)if((g&A[i])&&(g&B[j]))throw Error("unsafe quotient");
}
if(single.size!==13||forced.size!==11)throw Error("not tight");
```

## How many states must actually be rebuilt?

[An independent calculation](https://github.com/eliottcassidy2000/math/blob/a6e0b7955b168da9dfdb567e8a985c0913137491/research/gilbreath-cut-boolean-rank-nine-vs-eleven.md) found the same nine-versus-eleven separation. The intermediate budget has its own exact frontier. Give each reused state (or allowed merged block) cost zero for the fresh-state budget but cost one toward total width. Let any fresh rectangle cost one in both budgets. The exact minimum total widths are:

| Maximum fresh states | Reuse without merges | Reuse with safe merges |
| ---: | ---: | ---: |
| 0 | 13 | 11 |
| 1 | 12 | 10 |
| 2 | 11 | 10 |
| 3 | 10 | 10 |
| 4 | 10 | 10 |
| 5 | 10 | 9 |
| 6 | 9 | 9 |

Thus nine total cuts need **six** newly built states when old states must be reused intact, or **five** when merges are allowed. Width ten needs three or one, respectively. For the merge version it suffices to include the eleven blocks of the coarsest safe partition: any subset of a block has a smaller rectangle and can be replaced by the full block. Since those blocks are pairwise disjoint, this cannot cause a reuse collision. For a fresh rectangle extend to a maximal compatible rectangle, which never increases either cost. There are twenty-five maximal fresh rectangles here.

The two-budget set-cover proof is exact. Number the 52 accepted pairs and make every allowed rectangle into a coverage mask. For a budget (t,f) and current mask M, choose any uncovered pair and branch on each allowed rectangle covering it. Decrement t and, for a newly constructed rectangle, also f. A discarded branch either exceeds a budget or cannot cover the selected pair; every feasible cover contains at least one member of the branch list. Memoize by (M,t,f). For the tested cut the following independent code can be appended to the fixture verification; it exhausts every budget in the table, not only the displayed successes.

~~~js
const n=A.length,m=B.length;
const S=A.map(a=>B.reduce((s,b,j)=>s|((a&b)?1<<j:0),0));
const E=[];for(let i=0;i<n;i++)for(let j=0;j<m;j++)if(ok(i,j))E.push([i,j]);
const ALL=(1n<<BigInt(E.length))-1n;
const cov=(i,j)=>E.reduce((z,[u,v],k)=>(i>>u&1)&&(j>>v&1)?z|1n<<BigInt(k):z,0n);
const free=[];
for(let j=1;j<1<<m;j++){
 let mask=0,closure=(1<<m)-1;
 for(let i=0;i<n;i++)if((S[i]&j)===j){mask|=1<<i;closure&=S[i];}
 if(mask&&closure===j)free.push(cov(mask,j));
}
if(free.length!==25)throw Error("fresh rectangles");
const expand=g=>cov(A.reduce((v,w,i)=>v|((w&g)?1<<i:0),0),B.reduce((v,w,i)=>v|((w&g)?1<<i:0),0));
for(const [old,expected] of [
 [Array.from({length:14},(_,i)=>1<<i),[13,12,11,10,10,10,9]],
 [G,[11,10,10,10,10,9,9]]
]){
 const list=old.map(g=>[expand(g),0]).concat(free.map(g=>[g,1]));
 const at=E.map((_,i)=>list.filter(([g])=>(g>>BigInt(i))&1n));
 for(let f=0;f<expected.length;f++){
  const memo=new Set();
  function can(s,t,b){
   if(s===ALL)return true;
   if(t<=0)return false;
   const key=s+"."+t+"."+b;if(memo.has(key))return false;memo.add(key);
   let next=null;
   for(let j=0;j<E.length;j++)if(!((s>>BigInt(j))&1n)){
    const choices=at[j].filter(([,z])=>z<=b);
    if(!next||choices.length<next.length)next=choices;
   }
   return next.some(([g,z])=>can(s|g,t-1,b-z));
  }
  if(can(0n,expected[f]-1,f)||!can(0n,expected[f],f))throw Error("frontier "+f);
 }
}
~~~
