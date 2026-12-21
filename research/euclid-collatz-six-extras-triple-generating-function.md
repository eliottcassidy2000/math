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

## Distinct endpoints: there is just one four-word fiber at each depth ≥6

[The four- and five-way threshold replay](https://github.com/eliottcassidy2000/abstract-structures/blob/be4155fecf88d9df909ddd03e38f71c12fe6ee40/abstract-concepts/collatz-inverse-fiber-four-and-five-way-sharp-halving-budgets.md) shows no five-word fiber at budget r+6. Sorting words lexicographically from the **right** gives the following exact extension: at six extras the whole four-word accepting graph is a single path of length six with one initial self-loop. Thus the four-way fiber with core starts 7971, 7973, 7979, 7983 meeting at 1421 is the only such congruence fiber at depth six. At every greater depth the unique core is this one with a shared string of final valuation ones. This is a statement about residue classes for the stated budget, not one numerical endpoint per depth.

Reproduce the live graph using the earlier recurrence applied to three adjacent differences, scaling by the maximum excess over all four words. If two adjacent words have not yet differed, reject any letter that places them out of order. Exact states along the unique path (four excesses, three carries, distinction flags) are
```
(0,0,0,0; 0,0,0;0)  -> itself or
(0,0,0,4; 0,0,5;4)  ->
(0,0,2,5; 0,8,9;6)  ->
(1,3,4,6; 8,12,13;7) ->
(2,3,5,6; 8,10,9;7) ->
(6,3,6,6; 3,9,6;7) ->
(6,6,6,6; 2,6,4;7).
```
This table can be checked by the following closure certificate (use K=5 as well to verify the no-five bound, rather than taking it on trust).
```js
for (const K of [4,5]) {
 const q=[Array(2*K).fill(0)],ix=new Map([[q[0].join(),0]]), E=[],F=new Set;
 for(let i=0;i<q.length;i++){
  const w=q[i],a=w.slice(0,K),m=Math.max(...a),s=w.at(-1),b=[];
  E[i]=[]; if(a.every(x=>x===6)&&s===(1<<(K-1))-1)F.add(i);
  function rec(j,t){
   if(j<K){for(let x=a[j];x<=6;x++){
    if(j&&!(s>>(j-1)&1)&&b[j-1]>x)continue;
    b[j]=x;rec(j+1,Math.max(t,x));
   }return;}
   const f=2**(1+t-m),h=[];let d=s;
   for(let l=0;l<K-1;l++){
    const v=f*w[K+l]+2**(t-b[l])-2**(t-b[l+1]);
    if(v%3)return;
    h.push(v/3);if(b[l]!==b[l+1])d|=1<<l;
   }
   const u=[...b,...h,d],id=u.join();
   if(!ix.has(id)){ix.set(id,q.length);q.push(u);}
   E[i].push(ix.get(id));
  }
  rec(0,0);
 }
 const live=new Set(F);
 while(true){
  const n=live.size;
  for(let i=0;i<q.length;i++)if(E[i].some(j=>live.has(j)))live.add(i);
  if(live.size===n)break;
 }
 if(K===5){if(q.length!==3581||F.size)throw Error("five");continue;}
 if(q.length!==1429||live.size!==7||F.size!==1)throw Error("four");
 for(const i of [...live].sort((a,b)=>a-b))
  console.log(q[i],E[i].filter(j=>live.has(j)).map(j=>q[j]));
}
```

Hence from depth 8 there are **9r−31 fibers of size exactly three**, and one of size four, or **9r−30 distinct endpoint classes with at least three words**. At depths 6 and 7 the exact-three counts are 21 and 31 respectively. The subtraction differs by one depending on whether the four-word fiber is allowed in the count: a single four-word fiber contributes four unordered triples.
