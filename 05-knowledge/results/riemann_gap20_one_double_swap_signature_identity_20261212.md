# Trading away one double preserves the entire swap signature

On the fixed gap-20 lift with {103,127}, compare two coherent route problems for each of the same 130 cross-peak pairs. In the first, optimize width-two physical length and then total dial changes. In the second, permit only [one double in the entire trip](https://github.com/eliottcassidy2000/math/commit/84d40aed7684c2d3ec0b9b50a9d0ddd940193b42) and minimize physical length. The second is slower by two steps and one dial change. Nonetheless **the two problems have identical sets of literal swap signatures for every endpoint pair**, not just the same optimal toolkit cardinality. There are 150 pair-indexed signatures in each model. A signature is the unordered set of literal two-site swap labels used on a route.

Thus the [two dial-optimal 12-swap toolkits](https://github.com/eliottcassidy2000/math/commit/d9294a6c481676317296e5f316fe103b87645de3) work unchanged under the one-double restriction. The one-loss cost with the same 11 obligatory swap labels protected is unchanged at 13. The two models become distinguishable again when single-site actions are marked.

## All-action toolkits

Now charge one toolkit label for each permitted literal swap and one for each site permitted to be toggled singly. Single deletion and insertion at the same site use the same label. These are shared tool costs, not prices per traversal. All offsets below are ordinary offsets.

| Paths to support, for every pair | Minimum all-action labels | Composition of a witness |
|---|---:|---|
| Shortest two-width, then least dial total | 16 | 12 swap pairs and 4 single sites |
| Shortest with the unique double at the pivot | 17 | 12 swap pairs and 5 single sites |
| Both families | 17 | the same one-double witness works |

The four shared compulsory singleton sites are 280,444,1134,1176. In the one-double family every minimum all-action toolkit also chooses swap (594,1054), with the extra singleton chosen from {246,456,540,594,928,940,1180}. This gives seven minimum banks. Using the alternative swap-only optimum, (594,1176) instead of (594,1054), forces at least 18 action labels: its paths still exist, but need a less economical single-site library. Thus the equal swap signature does not imply identical route geometry or identical full action costs.

## Exact comparison through the pivot

The [coherent width-two route census](https://github.com/eliottcassidy2000/math/commit/91dd0c9a37f10f2b1de276a3a88b3ac1d428c0ec) counts the two arms terminating at fixed, compatible pivot addresses. It already retains full board sequences attaining the lowest dial total at minimum physical length. Convert each sequence to its set of literal action labels and combine arms with the crossing label.

For the one-double side, construct the single-dial graph on all 168,382 canonical addresses at cap 16 and size floor 198, keeping all six bases. The unique width-two edge that changes the residue at 61 is the 61/127 pivot. At any depth cap, BFS from each of its addresses uses *only* singles. Every one-double path must meet both, once, so a shortest route uses shortest single arms. Propagate labels along all edges of the shortest-arm DAG and union the two chosen sets with the gate label. This recurrence allows genuinely nonmonotone board paths. It recovers the known route lengths 8,9,10 with frequencies 4,38,88. With single sites marked, the numbers of signatures in these three tiers are 28,313,804.

Compare the swap projections row by row, using the actual ordered peak masks as keys. The sets agree without relabeling offsets or permuting endpoints. To optimize the larger action toolkit, use the same exact disjunctive covering search as for swaps alone. The four singleton sites and the eleven common forced swaps leave just two extra labels to select at the optimum. The row identity is an exact finite statement for this lift, not a general exchange law or an assertion about actual prime windows.

## Archive connections

- [Whole-contact erasures of ternary tournament phases](https://github.com/eliottcassidy2000/math/commit/8c8704c3ee0196e949e45939be236fbbf0f326ec) distinguish failure of a full contact from failure of one edge read, just as a swap-signature quotient here forgets the single-site tools.
- [The conditional Moore exterior diameter bound](https://github.com/eliottcassidy2000/math/commit/2266b2405e3e94ac2b0c9ab9e2d764ed5e9ca93b) separates a short route from the data needed to certify it. Here the projected route language stays the same while its full directed address lift changes.
- [A single-prime separator for totient exchanges](https://github.com/eliottcassidy2000/math/commit/2305618a881f56087eb9f68ab0ffb235fd7e1d71) motivates exposing the hidden marking that makes two otherwise equivalent optimal choices cost different amounts.

## Replay

Use the [one-double replay](https://github.com/eliottcassidy2000/math/commit/84d40aed7684c2d3ec0b9b50a9d0ddd940193b42) through the definition of `pack`, inside `graph`, stopping before the loop `for(let a=0;a<L;a++){pack(a,-1);`. Add `U` to its `BANK` return object. Replace the remaining part of that script with this collector; its `one` output holds the one-double bank:
```js
const p127=cols.findIndex(([_,i])=>B.Ps[i]===127);
for(let a=0;a<L;a++)pack(a,-1);
pack(p127,p61);
if(num.length!==168382||E[1]!==1833993||JSON.stringify(port)!=='{"18/39":1}')throw Error("lift geometry");
const comp={},pk=B.peaks.map(x=>bidx.get(BigInt(x)));
for(const [i,c] of B.group.entries())(comp[c]??=[]).push(pk[i]);
const [lft,rgt]=Object.values(comp).sort((a,b)=>a.length-b.length);
const labels=[],by=new Map(),bits=B.U.map((_,i)=>1n<<BigInt(i));
function tool(x,y){
 const z=masks[x]^masks[y];
 const name=B.U.filter((_,i)=>bits[i]&z).map(x=>2*x).join(",");
 if(!by.has(name)){by.set(name,labels.length);labels.push(name.split(",").map(Number));}
 return 1n<<BigInt(by.get(name));
}
const forced=tool(bd[gate[0]],bd[gate[1]]);
const hist={},counts={};
const pairKeys=[];const fam=[], cached=new Map();
function prepare(root,cap){
 const d=new Int16Array(num.length).fill(-1),Q=[root],keep=new Map([[root,new Set([0n])]]);d[root]=0;
 for(const u of Q){
  for(const z of edges[u])if(z%4===1){
   const v=(z-1)/4;if(d[v]<0&&H[bd[v]]<=cap){d[v]=d[u]+1;Q.push(v);}
  }
 }
 function bank(u){
  if(keep.has(u))return keep.get(u);
  const A=new Set();for(const z of edges[u])if(z%4===1){const v=(z-1)/4;
    if(d[v]===d[u]-1){const w=tool(bd[u],bd[v]);for(const a of bank(v))A.add(a|w);}
  }
  keep.set(u,A);return A;
 }
 return {d,bank};
}
for(const a of lft)for(const b of rgt){
 pairKeys.push([String(masks[a]),String(masks[b])]);const cap=Math.max(H[a],H[b]);if(!cached.has(cap))cached.set(cap,gate.map(g=>prepare(g,cap)));
 const opts=cached.get(cap);
 function arm(peak){
  let res=[];
  for(let j=0;j<2;j++)for(const i of ids[peak])if(opts[j].d[i]>=0)res.push([opts[j].d[i],i,j]);
  const D=Math.min(...res.map(r=>r[0]));res=res.filter(r=>r[0]===D);
  if(!res.length||new Set(res.map(r=>r[2])).size!==1)throw Error("phase crossing");
  const C=new Set();for(const [_,i,j] of res)for(const u of opts[j].bank(i))C.add(u);
  return [D,res[0][2],C];
 }
 const [a0,j,A]=arm(a),[b0,k,B0]=arm(b);if(j===k)throw Error("same phase");
 const n=a0+b0+1;
 hist[n]=(hist[n]||0)+1;
 const S=new Set();for(const x of A)for(const y of B0)S.add(String(x|y|forced));
 fam.push([...S]);counts[n]=(counts[n]||0)+S.size;
}
if(JSON.stringify(hist)!=='{"8":4,"9":38,"10":88}')throw Error("lengths");
return {labels,fam,hist,counts,pairKeys};
}
const one=graph(BANK,BANK);
```

For the width-two bank use the [previous toolkit replay](https://github.com/eliottcassidy2000/math/commit/d9294a6c481676317296e5f316fe103b87645de3) through its loop filling `both`. In `register` remove the early return for a single-site change. Before that loop define `const keys=[];`, then at the start of each pair append `keys.push([String(a),String(b)]);`. Store `two={keys,rows:both[1],labels}` in a separate scope. With `minimize` and `solve` from the toolkit replay, the following tests the identity and exact costs:
```js
function names(L,z,onlyPairs){
 return L.filter((a,i)=>(!onlyPairs||a.length===2)&&(BigInt(z)>>BigInt(i)&1n)).map(a=>a.join(",")).sort().join("|");
}
function sameRows(a,b){
 const ref=new Map(b.keys.map((k,i)=>[k.join(),[...new Set(b.rows[i].map(z=>names(b.labels,z,true)))].sort().join(";")]));
 let sizes=0;
 for(const [i,k] of a.pairKeys.entries()){
  const v=[...new Set(a.fam[i].map(z=>names(a.labels,z,true)))];
  sizes+=v.length;
  if(ref.get(k.join())!==v.sort().join(";"))throw Error("swap signatures at "+k);
 }
 if(sizes!==150||ref.size!==130)throw Error("swap census");
}
function optimum(A,labels){
 const q=minimize(A),z=q.parts.map(a=>solve(a.rs)),m=z.reduce((s,x)=>s|x.best,q.forced);
 if(A.some(o=>o.every(x=>(m&BigInt(x))!==BigInt(x))))throw Error("invalid option");
 return labels.filter((_,i)=>m>>BigInt(i)&1n);
}
function verify(one,two){
 sameRows(one,two);
 const t=optimum(one.fam,one.labels),u=optimum(two.rows,two.labels);
 if(t.length!==17||u.length!==16||t.filter(x=>x.length===2).length!==12||
    u.filter(x=>x.length===2).length!==12)throw Error("all-action optima");
 const b=1n<<BigInt(one.labels.findIndex(x=>String(x)==="594,1054"));
 if(optimum(one.fam.map(q=>q.filter(x=>!(b&BigInt(x)))),one.labels).length!==18)
   throw Error("alternative swap");
 const L=[...new Set(one.labels.concat(two.labels).map(a=>a.join(",")))];
 function cast(F,O){const m=O.map(a=>1n<<BigInt(L.indexOf(a.join(","))));
 return F.map(q=>q.map(x=>String(m.reduce((s,b,i)=>BigInt(x)>>BigInt(i)&1n?s|b:s,0n))));}
 if(optimum(cast(one.fam,one.labels).concat(cast(two.rows,two.labels)),L).length!==17)
   throw Error("common library");
}

verify(one,two);
```
