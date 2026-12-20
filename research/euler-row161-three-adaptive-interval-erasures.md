# Three announced interval erasures: six attempts are sharp

Use the original ten prime tests and the actual row-161 target on 2,097,152 half-gaps, in the [six-cut model](https://github.com/eliottcassidy2000/math/blob/cedc9fe5852cf9a27e8a8a401c8e5893c6eccba8/research/shannon-gilbreath-distinct-interval-mixed-fault-sharp-triangle-core.md). The allowed instruments in this proof are the fifteen distinct intervals on the six named cuts A,C,B,E1,E2,E3. For each one ask whether its sum mod 3 matches the reference. An erased reply is announced before choosing the next interval. Three erasures cost exactly six attempts, versus nine fixed; even if all intervals in the tape are legal, five attempts are impossible.

**Exact upper and lower replay.** In the upper model the signs of A and the three E cuts are negative, of C and B positive. A bad tape has some core displacement or displaces all E cuts. Enumerating all such assignments gives 47 distinct disagreement masks. In the lower model retain only the four actual pure bad witnesses. All arbitrary intervals can be dominated by an interval among the six cuts, except that singleton masks may recur more often. Adjoin five copies of each singleton mask to the lower relaxation; queries whose witness mask is empty never help. Because the three singleton witness regions have one cut apiece and E has three, the parallel multiplicities of pair masks are exactly one or three as used below. A state records successful checks g, attempted checks u, remaining erasures e and remaining depth b. Uncovered signatures must each retain at least e+1 unattempted distinguishing coordinates. For each attempted coordinate the successful branch must cover all signatures or continue, and the erased branch must also succeed when e>0.

```js
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
function sig(a){return E.reduce((s,[i,j],k)=>s+((a[i]!==a[j])<<k),0);}
const R=new Set;
for(let m=1;m<64;m++)if((m&7)||(m&56)===56)
 R.add(sig(Array.from({length:6},(_,i)=>(m>>i&1)*(i===1||i===2?1:2))));
function possible(S,n,e,b){
 const M=new Map,pop=a=>a?1+pop(a&(a-1)):0;
 function f(g,u,e,b){
  const q=S.filter(c=>!(c&g));
  if(!q.length)return true;
  if(b<=e||q.some(c=>pop(c&~u)<=e))return false;
  const key=[g,u,e,b].join();
  if(M.has(key))return M.get(key);
  for(let i=0;i<n;i++)if(!(u>>i&1)){
   const x=1<<i;
   if(q.some(c=>c&x)&&f(g|x,u|x,e,b-1)&&(!e||f(g,u|x,e-1,b-1))){
    M.set(key,true);return true;
   }
  }
  M.set(key,false);return false;
 }
 return f(0,0,e,b);
}
const bank=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
 for(let c=0;c<(j===3?3:1);c++)bank.push((1<<i)|(1<<j));
for(let i=0;i<4;i++)for(let c=0;c<5;c++)bank.push(1<<i);
const W=Array.from({length:4},(_,i)=>bank.reduce((s,m,j)=>s+((m>>i&1)<<j),0));
if(R.size!==47||!possible([...R],15,3,6)||possible(W,32,3,5))throw Error("budget");
```

The relaxation has exactly 32 instruments, so the bit masks fit the 32-bit operations (the signed high bit is treated as a bit, not a count). This does not assume anything about which larger patterns actually occur beyond the six-cut certificate. The result concerns only the final-prefix finite fixture, not arbitrary future prime tapes.
