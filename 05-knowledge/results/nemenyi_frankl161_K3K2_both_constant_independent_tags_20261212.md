# Frankl 161: both constant tight marks also exclude K3+K2

**Conditional chart exclusion.** In the stabilized \(n=15\) Frankl-161 model, assume the seven-edge split branch with exactly two projected degree-77 witnesses, and let the rank-four exterior graph be \(K_3+K_2\). Its both-constant branch has no 80-row lift. Together with the independently proved [one-varying](https://github.com/eliottcassidy2000/math/commit/d14a23e6469a86873187f8bbd6e3344b2d3f0099) and the earlier [both-varying](https://github.com/eliottcassidy2000/math/commit/298b52b472247247cb3f32ed788a30d35e130daa) exclusions, this eliminates the triangle-plus-edge graph from the remaining five-active-point charts under these assumptions. It does not close the path-plus-edge graph or raise the general lower bound.

## 1. A witness tag requires an independent active mask

Use the same \(x,y,z,u,v,H,L,T,I\) as in the [constant-coordinate lift budget](https://github.com/eliottcassidy2000/math/commit/3e370db856af93c507cc5a577e65201085f3f155). Now all \(x\)-edge bases carry both \(y,z\). Every \(y\)-basis avoids \(x,z\), and every \(z\)-basis avoids \(x,y\) by tight-mark separation. Because such a row lacks a constant mark and belongs to \(L\), it is outside \(H\); in particular no subset of it in \(\mathcal G\) belongs to \(H\). This both preserves its basis status after projection and rules out a witness tag together with a whole active graph edge: the latter would contain a rank-four packet facet in \(H\), as in the [independent one-varying check](https://github.com/eliottcassidy2000/math/commit/14c561ff7667db8b6743a9f6752d11456d8da9cc). Each basis therefore contains at most one witness (the 153-row cap test), and its active part must be independent whenever it has one.

For each of the two singleton tight traces, retain both witness bits in the packet output. The basis masks have jointly empty intersection on \(T+u+v\). The exact minimum number of tagged packet masks is **15** with no tag requirement, and **18** if any basis uses a witness. The replay below shows both minima and the corresponding 13/13 for \(P_3+K_2\). These are also lower bounds on the respective *physical rows outside the shell*. In a singleton tight trace only the co-singleton omitting the other tight mark can overlap the shell. If it does, a full inactive group is present. There must also be some other inactive group, since all the actual bases intersect only at their own tight mark. A full-active \(uv\) mask is forced in each group, which supplies an extra physical occurrence to replace the one potential shell overlap. If there is no full group there is no shell overlap to replace.

## 2. The three tag scenarios

Charge the same disjoint baseline \(n+4+3l=15+4+27=46\) for shell, witness-free complete-edge lifts, and the marked packets in trace \(00\). It remains to price layers \(10,01,11\).

* If both basis families use a tag somewhere, the singleton traces alone cost \(18+18\). The total is already at least 82.
* If exactly one basis family uses a tag, the singleton traces cost at least \(18+15\). Each adjoined pair of basis rows contributing to trace \(11\) has at most one witness tag; its projected masks jointly intersect trivially, by choosing the two basis rows independently. The 11/7/6 tagged shell screen from the constant-coordinate lift therefore still applies and costs at least six new rows there. The total is at least 85.
* If neither basis family uses a tag, every forced exterior mask in the double trace comes in all three tags. Apply the [double-trace untagged bound](https://github.com/eliottcassidy2000/math/commit/298b52b472247247cb3f32ed788a30d35e130daa) with \(m=5\): at least \(2m+1=11\) new rows if there is a full-inactive group, or at least \(3m=15\) otherwise. The argument uses only empty intersection, all three tags and the shell, not variation on the edge bases. Thus the total is at least \(46+15+15+11=87\).

Each case exceeds the 80-row budget. The earlier \(n>15\) exclusions and the other-graph frontiers are unaffected.

## Exact replay

The state records the points already omitted, generated tagged masks, and whether a witness-bearing basis was selected. Each unfinished omission can be supplied by choosing a basis omitting the first outstanding point. If a tagged basis is required, it may also be added before completion even if it omits no new point. The relaxed model intentionally does not enforce comparability or rank, so its lower bounds apply to the physical basis families.

```js
function minTagged(edges,needsTag){
 const T=31,W=96,U=127,L=new Set([0]);for(const e of edges)for(const s of [...L])L.add(s|e);L.delete(0);
 const f=[],pc=x=>{let c=0;for(;x;x&=x-1n)c++;return c},bit=x=>1n<<BigInt(x);
 for(let b=0;b<=U;b++)if((b&W)!==W&&(!(b&W)||!edges.some(e=>(b&e)===e)))f.push([b,U^b,[...L].reduce((a,s)=>a|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n)]);
 let B=3*L.size+1, sol, cnt=0;const M=Array.from({length:128},()=>new Set);
 function go(m,v,path,flag=0){
  if(pc(v)>=B||M[m].has(v|(BigInt(flag)<<128n)))return;M[m].add(v|(BigInt(flag)<<128n));cnt++;
  if(m===U&&(!needsTag||flag)){B=pc(v);sol=path;return;}
  const k=(U^m)&-(U^m);
  for(const [b,o,c] of f)if(o&k||needsTag&&!flag&&(b&W))go(m|o,v|c,[...path,b],flag||+(!!(b&W)));
 }
 go(0,0n,[]);return {l:L.size,B,sol,cnt};
}
const res=[[3,5,24],[3,5,6,24]].map(E=>[minTagged(E,false).B,minTagged(E,true).B]);
if(JSON.stringify(res)!=="[[13,13],[15,18]]")throw Error(JSON.stringify(res));
console.log(res);
```
