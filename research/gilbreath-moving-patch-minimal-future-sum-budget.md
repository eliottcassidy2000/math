# The moving patch forgets old heights and needs two new bits

Start with [the linked 26-site patch](https://github.com/eliottcassidy2000/math/blob/6dcb7ac51191764a2042f1d86fd9ffa57ca5b9ef/research/gilbreath-248-gap-moving-cut-exact-two-counts.md): same supplied row, independent toggles at its thirteen 0/4 entries, and the same three active flip marks a,b,c at sites 4,8,10 (zero-based). For predicting all continued cap-four verdicts, the minimum state is now **eight classes**, versus twelve on the [shorter collar](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md). Unlike the whole local 55-cone patch report, the future state stores only the old singleton breach predicate B=1[a=b=c=0], but it needs both final flips u,v. Its exact adaptive raw contiguous-sum price is **four**. Three adaptive cap experiments distinguish the eight states.

## Proof
Write E for the rightmost entries at every depth. A new height x gives Q[0]=x, Q[j+1]=|Q[j]−E[j]| by the original fold, so the right edge is sufficient. Direct finite folding for all completions gives the edge
```
[4v,4(u XOR v),2,0,0,0,0,2,2,0,2,2,2,0,0,0,2,2,2,0,0,0,H,0,H,0]
```
where H=2+4B. Every (B,u,v) occurs. The eight triples are distinguished by a depth-three tree of experiments starting from the same edge each time. First append (2,26). On breach use (6,30), then (0,48) if it breaches or (0,44) if not. On no breach instead use (6,34), then (0,40) if it breaches or (0,36) if not. These eight transcripts exhaust the eight states by the replay, which also proves minimality of the interface for arbitrary continuation words. Notice that the local report and future report are incomparable: old heights can vary between safe-in-the-singleton classes while B stays zero, and the last two toggles can change while every local report stays fixed.

For four raw sums, use the original two-read singleton test (site 4 and the inclusive interval [7,10] in zero-based patch indexing), then the two terminal singletons. To exclude three, fix the other eight flip sites to their actual values. Subtract supplied constants and divide by four: any possible raw interval is now an interval on the five raw bits a,1−b,1−c,u,v. The replay uses all 15 nonempty intervals on the projected five-site line, allowing any choice at each node. On a surviving set S the exact optimal tail cost is 0 if all its states agree, otherwise 1+ min_I max_z cost({s in S: interval I answers z}), ignoring non-splitting queries. That finite recursion gives four. Restricting the nuisance sites makes the original problem easier, so the lower bound survives their presence.

The [knight-query budgets](https://github.com/eliottcassidy2000/math/commit/ee706aaf3c1559527a1e859c80cd5ff93df5dfd3) motivate pricing only actual query families; [carry receipts in the Chan–Pak construction](https://github.com/eliottcassidy2000/math/commit/2103a345ecab2308a80e1a66f6857e88e279d2ff) suggest retaining a marked state instead of a terminal total; the [square-sum/Erdős–Straus comparison](https://github.com/eliottcassidy2000/math/commit/9466a99bdf50ebd3a995f7e73c1420e3daf76335) is a reminder to keep distinct kinds of terminal exits separate. The eight states classify synthetic completions and continuation tests, not actual prime segments beyond the supplied window.

## Replay
```js
const base=[24,22,24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2,2,0,0];
const I=base.flatMap((x,i)=>x===0||x===4?[i]:[]);
function right(row){let E=[];while(row.length){E.push(row.at(-1));row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));}return E;}
function step(E,x){let Q=[x];for(const e of E)Q.push(Math.abs(Q.at(-1)-e));return Q;}
const cap=(E,w)=>+(w.reduce(step,E).at(-1)>4);
const edges=new Map;
for(let m=0;m<1<<I.length;m++){
  const x=base.slice();I.forEach((i,j)=>{if(m>>j&1)x[i]=4-x[i];});
  const B=+((m&13)===0), u=m>>11&1,v=m>>12&1,H=2+4*B;
  const E=right(x), want=[4*v,4*(u^v),2,0,0,0,0,2,2,0,2,2,2,0,0,0,2,2,2,0,0,0,H,0,H,0];
  if(String(E)!==String(want))throw Error(m);
  edges.set([B,u,v].join(),E);
}
const T=new Set;
for(const E of edges.values()){
  const a=cap(E,[2,26]), b=cap(E,a?[6,30]:[6,34]);
  const c=cap(E,a?(b?[0,48]:[0,44]):(b?[0,40]:[0,36]));
  T.add([a,b,c].join());
}
if(edges.size!==8||T.size!==8)throw Error("interface");
const I5=[];for(let l=0;l<5;l++)for(let r=l+1;r<=5;r++)I5.push([l,r]);
const target=m=>2*(m>>3)+ +((m&7)===0);
const memo=new Map;
function depth(S){
  if(S.every(m=>target(m)===target(S[0])))return 0;
  const key=S.join();if(memo.has(key))return memo.get(key);
  let ans=Infinity;
  for(const [l,r] of I5){
    const bins=new Map;
    for(const m of S){
      let z=0;for(let j=l;j<r;j++)z+=((m>>j)&1)^+(j===1||j===2);
      if(!bins.has(z))bins.set(z,[]);bins.get(z).push(m);
    }
    if(bins.size>1)ans=Math.min(ans,1+Math.max(...[...bins.values()].map(depth)));
  }
  memo.set(key,ans);return ans;
}
if(depth(Array.from({length:32},(_,i)=>i))!==4)throw Error("read depth");
```
