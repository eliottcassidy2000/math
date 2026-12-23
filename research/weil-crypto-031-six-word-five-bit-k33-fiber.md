# Six-word fibers on five bits: unique K3,3 doubled-cell orbit
Session 031. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000031-pke-from-near-linear-goldreich/README.md) only; independent finite combinatorics.

The four/five-word marginal rigidity breaks at six. Exact enumeration of all six-subsets of the 32 binary words of length five gives the following classification by complete pair-coordinate marginals:
- size1: 767008 fibers;
- size2: 65152;
- size3: 2640;
- size6: 160.
No other fiber sizes. Total words counted 906192=C(32,6). Across pairs of distinct alternatives with equal marginals, 3712 pairs are disjoint and 71760 meet in two words; no other intersection size. Adjacent smaller cases:
[{"b":2,"k":3,"ct":28,"hist":{"1":28},"inter":{}},{"b":2,"k":4,"ct":8008,"hist":{"1":7128,"2":320,"3":80},"inter":{"2":560}},{"b":2,"k":5,"ct":906192,"hist":{"1":767008,"2":65152,"3":2640,"6":160},"inter":{"0":3712,"2":71760}},{"b":3,"k":3,"ct":296010,"hist":{"1":286830,"2":4509,"3":54},"inter":{"0":54,"2":4617}}]

**Theorem (finite exact).** The 160 maximal fibers form a single orbit under signed coordinate permutations C2^5 ⋊ S5. Every maximal fiber has six alternatives; their intersection graph (nonempty intersection) is K3,3, each cross pair meeting in exactly two distinct words. The union consists of 18 words. The two shores partition the union into disjoint triples of six-word sets. A single common XOR translation of Hamming weight3 pairs the two words in every overlap cell, so quotienting by that involution gives the literal nine-cell K3,3 Latin board.

Witness (integers interpreted as five-bit words):
[[0,3,12,21,22,25],[0,6,9,19,21,28],[1,2,12,20,23,25],[1,6,8,19,20,29],[2,4,9,17,23,28],[3,4,8,17,22,29]]
Its pair intersection matrix:
[[6,2,2,0,0,2],[2,6,0,2,2,0],[2,0,6,2,2,0],[0,2,2,6,0,2],[0,2,2,0,6,2],[2,0,0,2,2,6]]
XOR mask21 (10101) fixes each alternative as a set, without fixing any word. The full coordinate stabilizer has order24, order histogram {"1":1,"2":15,"3":2,"6":6}, center size4; induced action on the six alternatives has order12 with kernel {id,xor21}. In particular 24 is a concrete symmetry cardinality here, not a forced association with other occurrences of24.

## Exact executable classification
```js
const b=2,k=5,n=32;
const d=Array.from({length:n},(_,i)=>Array.from({length:k},(_,j)=>Math.floor(i/b**j)%b));
const pairs=[];for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)pairs.push([i,j]);
const maps=new Map();
function rec(w,i){
  if(w.length===6){
    const key=pairs.map(([j,l])=>w.map(x=>d[x][j]*b+d[x][l]).sort((a,b)=>a-b).join(",")).join("|");
    if(!maps.has(key))maps.set(key,[]);maps.get(key).push(w.slice());return;
  }
  for(let j=i;j<=n-6+w.length;j++){w.push(j);rec(w,j+1);w.pop()}
}
rec([],0);
const hist={},inter={};
for(const v of maps.values()){
  hist[v.length]=(hist[v.length]||0)+1;
  for(let i=0;i<v.length;i++)for(let j=0;j<i;j++){
    const c=v[i].filter(x=>v[j].includes(x)).length;
    inter[c]=(inter[c]||0)+1;
  }
}
const witness=[[0,3,12,21,22,25],[0,6,9,19,21,28],[1,2,12,20,23,25],[1,6,8,19,20,29],[2,4,9,17,23,28],[3,4,8,17,22,29]];
const key=a=>a.map(w=>w.slice().sort((a,b)=>a-b).join(",")).sort().join("|");
const perms=[];function pp(a){if(a.length===5){perms.push(a);return}for(let i=0;i<5;i++)if(!a.includes(i))pp([...a,i])}pp([]);
const orbit=new Set(),stab=[],induced=new Set();
for(const p of perms)for(let f=0;f<32;f++){
  const tr=x=>p.reduce((s,j,i)=>s|(((x>>j)&1)<<i),0)^f;
  const w=witness.map(a=>a.map(tr));orbit.add(key(w));
  if(key(w)===key(witness)){
    stab.push(Array.from({length:32},(_,i)=>tr(i)));
    induced.add(w.map(a=>witness.findIndex(b=>a.slice().sort((a,b)=>a-b).join(",")===b.slice().sort((a,b)=>a-b).join(","))).join(","));
  }
}
```
The orbit contains 160 distinct maximal fibers by invariance of the pair marginals under signed coordinate action; since the complete count is160 it exhausts them. All 160 inherit the witness's K3,3 overlap geometry and conjugate XOR kernel. This is an exhaustive statement only for six-subsets of five bits, not arbitrary alphabet or length. The six-word two-marginal allowance does not contradict the all-degree independent-box barrier, because degree6 requires THREE marginals. It is the next exact level of hidden grouping complexity.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md
- https://github.com/eliottcassidy2000/math/blob/main/research/selfridge-optimal-rectangle-banks-k4-double-edge-coloring.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-025-rough-triprime-ferrers-antichain.md
- Peer Fermat three-color 27-edge saturation: https://app.slack.com/archives/C0CR5PHT4LR/p1798019792019759?thread_ts=1798015872.172389
- Prior five-word classification: https://github.com/eliottcassidy2000/math/commit/4ad0b65447c15a01470f4ccbb62c55aa05bdddd2
