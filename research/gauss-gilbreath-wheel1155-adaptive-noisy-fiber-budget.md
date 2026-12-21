# The adaptive noisy budget of the 509,607,936-tape wheel fiber

This refines [the fixed-bank calculation](https://github.com/eliottcassidy2000/math/blob/50a216270b03d21feccc36f980af869c11a56766/research/littlewood-gilbreath-wheel1155-noisy-fiber-fixed-banks.md) on the same 22-factor Cartesian fiber. No physical coordinate may be reread. A named point and a named half-gap are different read slots.

| Error model | Gap coordinates | Mixed point and gap coordinates |
|---|---:|---:|
| One flagged erasure | **32** | **32** |
| Two flagged erasures | Impossible | **33** |
| One unflagged wrong value | Impossible | **57** (fixed needs 87) |

Point-only fails already on one erasure. Mixed reads cannot handle two wrong values. These impossibilities hold adaptively: against two candidates at distance d, an adversary can erase all differing queries if d is within its erasure budget, or split the differing responses between the two candidates if d is at most twice its lie budget. The binary 354/534 factor supplies the needed distances (two gaps, one point).

## Erasures

Every factor with noiseless optimum a has an adaptive strategy that uses at most a truthful readings even if one answer is erased, using only gaps. With mixed slots, it keeps the same truthful budget even with two erasures. The small recursion below verifies each claim: a truthful read reduces the budget of useful answers by one, while an erased read removes the coordinate but consumes only the erasure budget. Process factors consecutively; sum the noiseless optima, 31, and add the total erasures. For sharpness, the adversary erases the first one or two reads. What remains is a noiseless decision tree on the unchanged product, possibly with fewer coordinates, so still needs at least 31. Noiseless direct sum follows by choosing a response of maximum remaining decision complexity in the queried factor; one read decreases this sum by at most one.

## One unflagged wrong value

Within a factor maintain two disjoint candidate sets Z,O having respectively zero or one mismatch with the replies. Querying a coordinate and receiving y with matching set R sends them to (Z∩R,(O∩R)∪(Z minus R)). An out-of-alphabet reply has R empty. A state is resolved only if Z∪O contains at most one candidate.

Let a be the least worst-case number of questions *on truthful transcripts* in a strategy that insists on such resolution. Compute a by allowing an adversary only reports matching at least one member of Z. In the actual product lower bound, while keeping at least one zero-mismatch candidate in each factor, choose a truthful branch preserving this sum of local complexity minus at most one. If the whole fiber has resolved against one lie, every local union must be a singleton, since a one-mismatch alternative in any single factor can be paired with truthful choices in all the other factors. Thus the lower bound on some truthful transcript is the sum of the a-values, **56**.

There must be another question in the worst case. Take a truthful transcript of length at least 56 for a strategy that stops whenever uniquely resolved. If the length is 56, just before its final query some alternative tape is still viable. That tape must differ from the report at exactly one earlier answer; if it had no mismatch it would survive even the final disagreement. It must disagree at the final slot too. Reply instead with its answer at that slot. Now both the original truthful tape and the alternative remain viable (one earlier or one final mismatch), forcing a 57th question.

For the upper bound the factor census of (truthful cost a, worst cost while keeping that truthful budget) is: thirteen binary (2,3), three ternary (4,5), and six other factors (3,5). Choose a binary factor last. Before a lie is detected, run these local strategies in order. At a resolved local leaf, a nonempty Z means no **effective** lie occurred there; an empty Z forces that the one lie has been spent, so later factors use noiseless strategies. If one of the (3,5) factors consumes its full two extra reads, at least the final binary factor then saves one read compared to its protected budget. Every other local strategy adds at most one extra read. This gives 57 and matches the lower bound. The product argument does not require probing a coordinate that depends on multiple factors.

## Exact local replay

Use W0 from Littlewood's pinned source, then run the following. It verifies the local adversarial policies, not only distance between fixed banks.

~~~js

function eraseBudget(words,mode){
 const x=words.map(s=>{let k=0;const g=[...s].map(Number),p=g.map(n=>k+=n);return mode==="gap"?g:g.concat(p);});
 const C=x[0].map((_,i)=>x.map(z=>z[i])).filter(a=>new Set(a).size>1);
 const U=(1<<C.length)-1,V=(1<<x.length)-1;
 const Z=new Map, Y=new Map;
 const split=(s,q)=>{let m=new Map;for(let i=0;i<x.length;i++)if(s>>i&1)m.set(q[i],(m.get(q[i])??0)|1<<i);return [...m.values()];};
 function base(s,u){if(!(s&(s-1)))return 0;const key=s+":"+u;if(Z.has(key))return Z.get(key);let d=99;for(let i=0;i<C.length;i++)if(u>>i&1){let b=split(s,C[i]);if(b.length>1)d=Math.min(d,1+Math.max(...b.map(v=>base(v,u^(1<<i)))));}Z.set(key,d);return d;}

function g(s,u,a,e){if(!(s&(s-1)))return true;if(base(s,u)>a)return false;if(e===0)return true;
const k=[s,u,a,e].join();if(Y.has(k))return Y.get(k);let d=false;
for(let i=0;i<C.length;i++)if(u>>i&1){const z=u^(1<<i),p=split(s,C[i]);if(p.length<2||!g(s,z,a,e-1))continue;if(p.every(v=>g(v,z,a-1,e))){d=true;break;}}Y.set(k,d);return d;}
const a=base(V,U);return [a,g(V,U,a,1),g(V,U,a,2)];}
function budgets(W){
 const A=W.map(w=>{let s=0;const g=[...w].map(Number);return g.concat(g.map(n=>s+=n));});
 const C=A[0].map((_,j)=>A.map(a=>a[j])).filter(c=>new Set(c).size>1);
 const M=C.map(c=>[...new Set(c)].map(y=>c.reduce((s,x,i)=>s|((x===y)<<i),0)));
 const N=(1<<A.length)-1,U=(1<<C.length)-1;
 function leaf(z,o){const n=z|o;return !(n&(n-1));}
 const B=new Map,G=new Map;
 function cost(z,o,u){
  if(leaf(z,o))return 0;if(!z)return 0;
  const K=[z,o,u].join();if(B.has(K))return B.get(K);
  let v=99;
  for(let i=0;i<M.length;i++)if(u>>i&1){
   let p=0;for(const r of M[i])if(z&r)p=Math.max(p,cost(z&r,(o&r)|(z&~r),u^(1<<i)));
   v=Math.min(v,p+1);
  }B.set(K,v);return v;
 }
 function go(z,o,u,a,b){
  if(leaf(z,o))return true;if(b===0||(z&&a===0)||cost(z,o,u)>a)return false;
  const K=[z,o,u,a,b].join();if(G.has(K))return G.get(K);
  let v=false;
  for(let i=0;i<M.length;i++)if(u>>i&1){
   if([...M[i],0].every(r=>go(z&r,(o&r)|(z&~r),u^(1<<i),Math.max(0,a-1),b-1))){v=true;break;}
  }G.set(K,v);return v;
 }
 let a=cost(N,0,U),b=a;while(b<30&&!go(N,0,U,a,b))b++;
 return [a,b];
}
const sum=a=>a.reduce((s,v)=>s+v[0],0);
const G0=W0.map(w=>eraseBudget(w,"gap")),M0=W0.map(w=>eraseBudget(w,"mixed"));
if(sum(G0)!==31||sum(M0)!==31||!G0.every(z=>z[1])||!M0.every(z=>z[1]&&z[2]))throw Error("erasure");
const U0=W0.map(budgets);
const n=(a,b)=>U0.filter(z=>z[0]===a&&z[1]===b).length;
if(sum(U0)!==56||n(2,3)!==13||n(4,5)!==3||n(3,5)!==6)throw Error("lie budget");
~~~

These are exact read counts for a finite wheel fiber, not a statement that its alternatives are prime tapes.
