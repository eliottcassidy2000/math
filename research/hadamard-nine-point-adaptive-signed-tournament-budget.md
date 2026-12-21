# Sharp adaptive reads of a signed nine-point difference

[Cauchy's fixed register](cauchy-nine-point-tournament-register-sharp-fault-budget.md) chooses an orientation in each of the four inverse pairs of nonzero differences. Every one of the 16 layers is a legitimate orientation on either of the nine-point elliptic groups. A layer can be read only once, even if its query is erased. Adaptive queries improve the fixed results.

| wrong bits allowed | announced erasures | sharp adaptive queries |
|---:|---:|---:|
| 0 | 1 | 4 |
| 1 | 0 | 6 |
| 1 | 1 | 7 |
| 2 | 0 | 9 |
| 2 | 1 | 10 |
| 3 | 0 | 12 |
| 3 | 1 | 13 |

For a lower bound let the adversary erase the first e queries. Pad the remaining binary decision tree to depth q. For any true label there are exactly Σ_(j=0)^t binom(q,j) possible transcripts, since each sequence of lie positions determines a unique bit transcript even under adaptive queries. These transcript families for the eight labels must be disjoint, giving 8Σ binom(q,j)≤2^q. At each displayed depth lowered by one this fails for t≤2. See the separate three-lie lower bound below.

For the upper bound the following deterministic JavaScript generates a no-reread witness and independently replays every legal answer at every reachable node. States store lie counts for all eight labels, which is the only information needed to choose a subsequent layer. The generation search uses the same counting bound after a prefix. The independent check does not use that pruning and rejects an ambiguous leaf or a repeated physical layer. Verified replays: [{"t":0,"e":1,"d":4,"leaves":32,"depth":4},{"t":1,"e":0,"d":6,"leaves":44,"depth":6},{"t":1,"e":1,"d":7,"leaves":304,"depth":7},{"t":2,"e":0,"d":9,"leaves":260,"depth":9},{"t":2,"e":1,"d":10,"leaves":2542,"depth":10}].

```js

const ans=Array.from({length:16},(_,x)=>Array.from({length:8},(_,i)=>(x>>(i>>1)&1)^(i&1)));
function go(L,E,D){
 const memo=new Map();let nodes=0;
 function rec(a,u,l,e){
  const k=[a.join(""),u,l,e].join(":");if(memo.has(k))return memo.get(k);
  nodes++;
  if(a.filter(b=>b<=L).length<=1)return "done";
  if(l<=e)return null;
  function v(r,t){let c=1,s=1;for(let j=1;j<=Math.min(r,t);j++){c=c*(t+1-j)/j;s+=c;}return s;} let vol=a.reduce((s,b)=>s+(b>L?0:v(L-b,l-e)),0);
  if(vol>2**(l-e))return null;
  for(let q=0;q<16;q++)if(!(u>>q&1)){
   let x=[];for(let r=0;r<2;r++){x[r]=rec(a.map((b,i)=>Math.min(L+1,b+(ans[q][i]!==r))),u|1<<q,l-1,e);if(x[r]===null)break;}
   if(x.length!==2||x[1]===null)continue;
   if(e){x[2]=rec(a,u|1<<q,l-1,e-1);if(x[2]===null)continue;}
   let t=[q,...x];memo.set(k,t);return t;
  } memo.set(k,null);return null;
 }
 const tree=rec(Array(8).fill(0),0,D,E);return {tree,nodes};
}

function verify(tree,T,E,D){
 let leaves=0,depth=0;
 function walk(t,used,a,e,k){
   const live=a.filter(b=>b<=T).length;
   if(!live)return;
   if(t==="done"){if(live!==1||k>D)throw Error("ambiguous/overlong");leaves++;depth=Math.max(depth,k);return;}
   if(!Array.isArray(t)||k>=D||(used>>t[0]&1))throw Error("missing or repeated query");
   const q=t[0];
   for(let r=0;r<2;r++)walk(t[1+r],used|(1<<q),a.map((b,i)=>b+(ans[q][i]!==r)),e,k+1);
   if(e)walk(t[3],used|(1<<q),a,e-1,k+1);
 }
 walk(tree,0,Array(8).fill(0),E,0);return {leaves,depth};
}

for(const [t,e,d] of [[0,1,4],[1,0,6],[1,1,7],[2,0,9],[2,1,10]]){
 const {tree}=go(t,e,d);
 console.log(t,e,d,verify(tree,t,e,d));
}
```

There is no difference between the budgets of the two group laws in this model. This is a cost of identifying a signed difference, not recovering composition or selecting a marked regular group. The lower bound is a transcript-level pigeonhole principle rather than a flattening-rank argument.

## Three lies and the physical limit

Three wrong answers need exactly **12**, or **13** with one announced erasure. The same upper verifier finds and replays these two witnesses: [{"t":3,"e":0,"d":12,"leaves":1552,"depth":12},{"t":3,"e":1,"d":13,"leaves":19536,"depth":13}]. For the sharp lower bound the complete search above returns null at go(3,0,11), visiting 1769404 states. Any tree for three lies and one erasure can be forced to spend its first query on an erasure; 11 remaining queries are therefore insufficient even if the erased layer could be restored to the available bank.

**Four lies are impossible at any depth without reread.** Pick two different labels from distinct inverse pairs; their full sixteen-layer words have distance eight. Answer all queries by a common tape at distance four from each. Adaptive selection cannot distinguish the two, since all possible queries already occur on that tape.
