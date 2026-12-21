# Exactly six extra halvings: an all-depth count of Collatz triples

This counts unordered triples of distinct valuation words sharing an endpoint class at odd-step depth r and budget r+6. A fiber with m≥3 words contributes binom(m,3), not one. It extends the [two-word live graph](https://github.com/eliottcassidy2000/math/blob/2c6ba0e7621069b17fa90ff114b4bc21c92619e5/research/euclid-collatz-four-extras-complete-fiber-classification.md) and the [six-extra existence result](https://app.slack.com/archives/C0CR5PHT4LR/p1797896372058089). This is the exact finite-budget sector of the public [Principia inverse-fiber question](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction), not a bound on arbitrary fibers.

The ordinary generating function is
```
(5z^4+5z^5+5z^6+z^7+z^8)/(1−z)
  + (3z^5+4z^6+2z^7)/(1−z)^2.
```
The counts are 5,13,25,35,45 at depths 4 through 8; from depth 8 onward the answer is 9r−27. A triple represents three actual odd predecessors for all sufficiently large odd lifts of its endpoint class.

## Exhaustive finite recurrence

Reuse the two-word suffix carry transition from the linked note on words 1 and 2, and words 1 and 3. Scale both differences by the **same** maximum excess over all three words. Record three pairwise distinction bits, since compare-to-first alone does not guarantee the other two words differ. An acceptable full node has all excess counts 6 and all distinction bits set. The graph closes at 2,113 reachable nodes, of which 286 can reach a terminal node. Delete self-loops and the live graph is acyclic. Each skeleton path of length l traversing h nodes with self-loops contributes z^l/(1−z)^h. The following reproducible tally counts ordered paths; divide by 6 for unordered triples.

```js
const S=6, q=[[0,0,0,0,0,0]], ix=new Map([[q[0].join(),0]]), E=[], F=new Set;
for(let i=0;i<q.length;i++){
 const [a,b,c,u,v,d]=q[i],m=Math.max(a,b,c); E[i]=[];
 if(a===S&&b===S&&c===S&&d===7) F.add(i);
 for(let x=a;x<=S;x++) for(let y=b;y<=S;y++) for(let z=c;z<=S;z++){
  const n=Math.max(x,y,z),f=2**(1+n-m);
  const j=f*u+2**(n-x)-2**(n-y), k=f*v+2**(n-x)-2**(n-z);
  if(j%3 || k%3) continue;
  const t=[x,y,z,j/3,k/3,d|(x!==y?1:0)|(x!==z?2:0)|(y!==z?4:0)];
  const key=t.join(); if(!ix.has(key)){ix.set(key,q.length);q.push(t);}
  E[i].push(ix.get(key));
 }
}
const live=new Set(F);
while(true){
 const was=live.size;
 for(let i=0;i<q.length;i++) if(E[i].some(j=>live.has(j))) live.add(i);
 if(live.size===was)break;
}
const memo=new Map,vis=new Set;
function paths(i){
 if(memo.has(i))return memo.get(i);
 if(vis.has(i))throw Error("nontrivial live cycle");
 vis.add(i);const ans=new Map;
 function add(l,h,c){h+=+E[i].includes(i);const k=[l,h].join();ans.set(k,(ans.get(k)||0)+c);}
 if(F.has(i))add(0,0,1);
 for(const j of E[i])if(j!==i&&live.has(j))for(const [k,c] of paths(j)){
  const [l,h]=k.split(",").map(Number);add(l+1,h,c);
 }
 vis.delete(i);memo.set(i,ans);return ans;
}
if(q.length!==2113||live.size!==286||F.size!==66)throw Error("graph count");
const got=JSON.stringify([...paths(0)].sort());
const want='[["4,1",30],["5,1",30],["5,2",18],["6,1",30],["6,2",24],["7,1",6],["7,2",12],["8,1",6]]';
if(got!==want)throw Error(got);
```
The distinction bits and the shared terminal class are essential; counting independently compatible pair forms would not give a triple.