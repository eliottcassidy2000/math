# Four flags with triangle blocks still admit exact weighted carriers

This closes the gap between the [three-flag matching algorithm](https://github.com/eliottcassidy2000/math/commit/8d2d0f1a503750c3c327c41c3f312c56ca5ef007) and [Gauss's five-flag APX-hardness](https://github.com/eliottcassidy2000/math/commit/74c6b418d9a66cecf8c1a7551852828e4e2d7e82). There are four nested connectivity flags on the same vertices, all proper blocks have at most three vertices, the final block is the whole carrier, and costs are nonnegative. Forbidden edges and forced nested pairs are allowed. **The minimum-cost carrier is polynomial-time computable.** The apparent third-way interactions reduce to two-terminal gadgets on paths, not to general three-set packing. Thus five flags is sharp for hardness with triangle-only proper blocks, subject to P≠NP.

## Omission model

As in the three-flag algorithm, test local host connectivity, include all forced pairs (including both edges of a truncated allowed triangle), and contract the components of the union of all allowed inside edges for the final external spanning tree. These components are forced to be connected in any valid solution, so outside costs separate exactly. Deduplicate identical triple constraints. Omit optional internal edges to maximize their total saved cost, with each triangle allowed to lose at most one edge.

An optional edge belongs to at most four distinct triangle constraints. If it belongs to one or two, call it a singleton or pair matching edge respectively. A pair belonging to at least three distinct triangles gives a *group*: those triangles can all be consumed by one shared omission, or the omission is declined and the constraints become individually available.

## Why the groups have just two external terminals

Fix the group's shared physical side ab. Any other side in one of its triangles contains a or b. In a flag already containing ab in a proper triangle, no distinct triangle in that flag can contain one of these other sides: those other sides meet that flag's block at a or b, and a partition forbids the overlap. Identical triangles have already been deduplicated. Since at least three flags are used by ab, there is at most one outside flag. Only the triangle containing a and the triangle containing b in that flag can supply any external neighbors of this group. If all four flags contain ab, there are none. Furthermore, at any *one constraint* of the group, its two other sides cannot extend to two different outside triangles: those sides meet at the third vertex, which belongs to only one outside block. If they extended to the same triangle, it would be the original one. Thus each group constraint has at most one external pair edge.

This also proves that two groups never share a constraint. A second shared side would need at least two other triangle constraints, but every side except ab has at most one. Consequently the group-to-group multigraph, making one edge for each actual pair-omission link, has degree at most two: a link is determined by its outside group constraint, and that constraint accepts at most one link. Each component is a path, a cycle (including two parallel links), or an isolated group. A component has at most two distinct ordinary terminal constraints outside it. A path interior or cycle uses both of its outside-neighbor slots on group-to-group links. An endpoint uses one; an isolated group uses none and hence has at most two ordinary neighbors. Several links to the same ordinary constraint may coexist, but only one can be selected.

## Exact weighted elimination to matching

For a group component C and subset S of its at most two ordinary terminals, compute F_C(S): maximum saving inside C, including link weights to outside, subject to consuming exactly the terminals in S. There are only four such values. To compute one in linear time, run a path dynamic program. A group is of size three or four; at each interface record which of its incident group-to-group links are chosen. Its constant-size transfer rejects reusing a group constraint and otherwise maximizes over the shared omission and the available private singleton omissions. Enforce disjoint use of the two terminals with two Boolean flags, charging each chosen link weight once. For a cycle choose the first link-state, run the same path transfer and require it to close; only constantly many choices. This proof also gives backtracking of the actual omissions.

Now put F_C(empty) into the baseline. Encode a singleton terminal S={v} by an edge of weight F_C(S)−F_C(empty) from v to *one common private dummy for this component*. Encode the two-terminal choice by an edge between the terminals with the corresponding excess weight. Omit impossible choices. The common dummy forbids taking both singleton choices from the same component; any two-terminal choice conflicts with either singleton at its endpoint. Ordinary singleton/pair omissions not incident with groups are just ordinary matching edges, with private dummies for singleton constraints. Thus one maximum-weight matching gives the exact additional saving. Recover the underlying selections by backtracking. This works for arbitrary nonnegative cost ratios; no assumption that a shared omission is cheaper than a private one is used.

For a literal two-group path, take flags containing respectively
```
  1: abc
  2: abd, cef
  3: abg, ceh
  4: ace.
```
The shared groups are ab and ce, linked through the omission ac between abc and ace. Within each flag the listed blocks are disjoint. Completing by singletons realizes the motif without any proper block of size four.

## Replay

This checks the two-terminal contraction on 480 weighted omission graphs with group paths, group cycles, the same ordinary terminal at both ends, and alternative terminal links. For the small replay, evaluate each component by explicit set packing rather than the path reduction, and the final matching also by subset DP. The theorem's running time uses the path transfer and ordinary weighted matching.

```js
function verify(){
 const assert=b=>{if(!b)throw Error("test");}; let seed=123456;
 const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
 const solve=(items,used=0)=>{
  const M=new Map();
  function f(i,b){if(i===items.length)return 0;const key=i+":"+b;if(M.has(key))return M.get(key);
    const [a,w]=items[i],s=a.reduce((x,j)=>x|(1<<j),0);
    const z=Math.max(f(i+1,b),s&b?-Infinity:w+f(i+1,b|s));M.set(key,z);return z;
  }return f(0,used);
 };
 function compressed(g,n,F){
  let group=x=>x<3*g?Math.floor(x/3):-1;
  let par=Array.from({length:g},(_,i)=>i);const p=x=>par[x]===x?x:p(par[x]);
  for(let [a]of F){const k=a.map(group).filter(x=>x>=0);for(let x of k)par[p(x)]=p(k[0]);}
  const comp=new Map(),basic=[];
  for(let [a,w]of F){const k=a.map(group).filter(x=>x>=0);if(!k.length)basic.push([a,w]);else{const i=p(k[0]);if(!comp.has(i))comp.set(i,[]);comp.get(i).push([a,w]);}}
  let c=0,dummy=n;
  for(let L of comp.values()){
    const terminals=[...new Set(L.flatMap(([a])=>a.filter(x=>group(x)<0)))];assert(terminals.length<=2);
    const rest=L.filter(([a])=>a.every(x=>group(x)>=0)),ports=L.filter(([a])=>a.some(x=>group(x)<0));
    const base=solve(rest);c+=base;
    const best=new Map();
    for(let z=1;z<2**ports.length;z++){
     let mark=0,T=[],cost=0,ok=true;
     for(let i=0;i<ports.length;i++)if(z>>i&1){const [a,w]=ports[i];for(let x of a){
       if(mark>>x&1)ok=false;mark|=1<<x;if(group(x)<0)T.push(x);
     }cost+=w;}
     if(ok){T.sort((a,b)=>a-b);const k=T.join(","),v=cost+solve(rest,mark)-base;best.set(k,Math.max(best.get(k)??0,v));}
    }
    for(let [k,w]of best){let T=k.split(",").map(Number);basic.push([T.length===1?[T[0],dummy]:T,w]);}dummy++;
  }
  return c+solve(basic);
 }
 let instances=0;
for(let g=1;g<=4;g++)for(let type=0;type<3;type++)for(let it=0;it<40;it++){
 const n=3*g+3,F=[],add=a=>F.push([a,1+rand(20)]);
 for(let h=0;h<g;h++){add([3*h,3*h+1,3*h+2]);for(let j=0;j<3;j++)if(rand(3))add([3*h+j]);}
 for(let h=0;h+1<g;h++)add([3*h+1,3*(h+1)]);
 if(type===0&&g>1)add([3*(g-1)+1,0]);
 else{add([0,3*g]);if(type===1)add([3*(g-1)+1,3*g+1]);else add([3*(g-1)+1,3*g]);}
 if(g===1&&type===1&&rand(2))add([2,3*g]);
 for(let i=3*g;i<n;i++){if(rand(2))add([i]);for(let j=i+1;j<n;j++)if(rand(2))add([i,j]);}
 assert(solve(F)===compressed(g,n,F));instances++;
}
return instances;
}
if(verify()!==480)throw Error("census");
```
