# Sharp label erasure for vertex-star balances

Start from [the vertex-star fiber model](https://github.com/eliottcassidy2000/math/blob/9c0f887ed9efcd210db064d86c2831ee0a06a56d/research/cauchy-pollock-vertex-star-fiber-reuse-spectrum.md) for a connected cubic component. All physical magnitudes are usable at most once per sign. An adversary may forbid individual physical star labels at any vertices and seeks to rule out a balance using exactly t labels per vertex. If every edge fiber has size f, with 1≤t≤f, the **exact minimum total number of forbidden physical labels** is

    (f−t+1) f².

In a K4 with fiber size two, this costs four label erasures to prevent an eight-slot balance, and eight to prevent a four-slot balance. The argument does not assume the adversary concentrates at one vertex.

## Lower bound

Draw an independent random ordering of the f physical magnitudes on each edge. In turn i use the i-th magnitude on every edge; at every vertex use the induced physical star label with the orientation prescribed by the model. Each turn balances on its own, and any subset of t turns balances with the stated reuse cap. A specified forbidden label occurs with probability f/f³=1/f² across this board, as the three edge registers are independent and repetition in a given fiber is impossible. Thus if fewer than (f−t+1)f² labels are forbidden, the expected number of forbidden occurrences is less than f−t+1. Some board has at most f−t forbidden occurrences. After deleting every turn with any forbidden occurrence, at least t compatible turns remain. This is an existence proof; assigning the edge permutations successively while keeping the conditional expectation nonincreasing derandomizes it.

## Upper bound, including a distributed attack

On one edge choose f−t+1 magnitudes. Assign responsibility for excluding each chosen magnitude to either endpoint, and suppress the f² labels using that magnitude at that endpoint. The cost is exactly (f−t+1)f². In a physical balance the complete histograms on that edge agree between endpoints, so a magnitude removed from either side cannot occur. At most t−1 turns survive. The attack need not be concentrated at one vertex.

For unequal sizes f_e and M=min f_e, draw a uniformly ordered M-subset on every edge. Writing d_v for the number of forbidden labels at vertex v, a sufficient criterion for a surviving t-turn balance is
`M sum_v d_v / product_{e incident to v} f_e < M−t+1`.
For example, the global minimum number of erasures is at least the ceiling of (M−t+1) min_v product f_e/M. An edge attack costs (f_e−t+1) times the smaller product of the other fiber sizes at its endpoints. Thus the bounds still agree if a vertex of minimum box size is incident to an edge of minimum fiber size. No equality is claimed for arbitrary uneven fibers.

## Replay

The finite check enumerates all synchronized K4 boards (one edge order fixed by a common renaming of turns), checks boundary attacks for all t, and tests all 6,274 two-label deletions across f=2,3. This is a statement about magnitude balance under deletions, not about arbitrary modular cubic identities or a positive-integer Pollock bound.

```javascript
// K4, two or three physical magnitudes per edge. Enumerate synchronized turn boards.
const edge=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]
const vE=Array.from({length:4},(_,v)=>edge.flatMap((ends,i)=>ends.includes(v)?[i]:[]))
function permutations(a){return a.length?a.flatMap(x=>permutations(a.filter(y=>y!==x)).map(p=>[x,...p])):[[]]}
function test(f){
 const perms=permutations(Array.from({length:f},(_,i)=>i)), codes=[]
 function rec(stack){
  if(stack.length===6){
   codes.push(Array.from({length:f},(_,j)=>vE.reduce((s,es,v)=>s|(1n<<BigInt(v*f**3+es.reduce((h,i)=>h*f+stack[i][j],0))),0n)));return
  }
  for(const p of stack.length?perms:perms.slice(0,1))rec([...stack,p])
 }
 rec([])
 const good=(mask,t)=>codes.some(turns=>turns.filter(s=>!(s&mask)).length>=t)
 const cut=(d)=>{let s=0n;for(let a=0;a<d;a++)for(let b=0;b<f;b++)for(let c=0;c<f;c++)s|=1n<<BigInt(a*f*f+b*f+c);return s}
 for(let t=1;t<=f;t++){
  const d=f-t+1
  if(good(cut(d),t)||!good(cut(d)^(1n<<BigInt(d*f*f-1)),t))throw Error([f,t])
 }
 let count=0
 for(let i=0;i<4*f**3;i++)for(let j=0;j<i;j++){
  if(!good((1n<<BigInt(i))|(1n<<BigInt(j)),f))throw Error([f,i,j]);count++
 }
 return [f,codes.length,count]
}
return [test(2),test(3)]
```
