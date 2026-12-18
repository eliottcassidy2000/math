# Eighteen pinned two-crossing Petersen drawings cover all planar two-edge repairs

The [adversarial deletion reserve](https://github.com/eliottcassidy2000/math/blob/0e47dce0ed0d237a571b872ca8bd7afb7c5442be/research/petersen-planar-repair-adversarial-first-deletion-banks.md) chooses a legal second edge. Here the two deleted edges are given: keep a bank of complete drawings, and select one whose *existing* vertex and edge placements work after that deletion. The exact answer is **18 drawings** when every stored drawing is a good drawing with the minimum of two crossings. No vertices may be moved after the deletion. A bank with 18 drawings can also be made entirely integral with straight edges, using the [straight integral two-crossing realization](https://github.com/eliottcassidy2000/math/blob/8152e811f426b4f681c63c773b1ccbd147817429/research/weil-harborth-kuratowski-petersen-integral-crossings.md) as the common coordinate template and changing its labels.

Each two-crossing drawing has four distinct crossing edges: a shared edge would contradict the nonplanarity of Petersen minus any one edge. Exactly four possible two-edge deletions remove both crossings, one choice from each crossing pair. The 60 legal two-edge repairs from the [repair census](https://github.com/eliottcassidy2000/math/blob/c2fe16b0b32b182f3fa16adbdedd00f5c63eb1cf/research/hardy-kuratowski-petersen-integral-planar-repair-threshold.md) thus give the superficial lower bound 15. The packing constraint raises it to 18.

## Finite exact reduction

Use the [exhaustive rotation classification](https://github.com/eliottcassidy2000/abstract-structures/blob/87bd1ce9d8f958e2f564e234ea7c11de82c52942/abstract-concepts/petersen-two-crossing-rigidity-and-flow-signature.md) as input: every good two-crossing pattern is in a single 60-element orbit under permutations of the five Kneser labels. Start with the [determinant drawing](https://github.com/eliottcassidy2000/math/blob/240e20ddfb383a9fb5679bc581a28ce50f47e4b8/research/harborth-petersen-kuratowski-crossing-preserving-integral-bend-budget.md) and identify its vertices with the following 2-subsets of {0,1,2,3,4}:
```
02 13 24 03 14 34 04 01 12 23
```
Its two crossings involve edge-index pairs (6,4) and (7,0), in the edge ordering below. For each of the 120 permutations calculate the four qualifying repairs, deduplicate equal sets, and take their union. This gives 60 four-element sets on 60 repairs: no possible bank was lost by this reduction, and the union equals the full planar repair census. Each four-element set is realized by relabeling one pinned drawing. The crossing-pattern classification also lets us substitute an integral straight-edge template by a label permutation.

The covering search fixes the first chart by transitivity. It branches on an uncovered repair, trying every chart containing it that could still finish at the budget. If |left| exceeds four times the remaining budget, no completion is possible. The memo records only failed states, which remain failed at smaller budgets. The result is no covers for 15, 16 and 17; a cover at 18. This does not optimize banks allowed to include nonminimal drawings, nor require one single geometric placement to cover all repairs.

## Exact replay

The result gives all 18 permutations and their four repair labels.
```js
const {p,E}={"best":2,"p":[[67,44],[9,38],[19,24],[4,36],[2,54],[15,5],[4,47],[46,40],[10,15],[35,42]],"E":[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]],"bend":[[0,5]]};
const atlas=(p,E)=>{
 const norm=(a,b)=>a<b?`${a},${b}`:`${b},${a}`,D=(i,j,k)=>(p[j][0]-p[i][0])*(p[k][1]-p[i][1])-(p[j][1]-p[i][1])*(p[k][0]-p[i][0]);let cs=[];
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){const [a,b]=E[i],[c,d]=E[j];if(D(a,b,c)*D(a,b,d)<0&&D(c,d,a)*D(c,d,b)<0)cs.push([i,j]);}
 const L=Array.from({length:10},(_,i)=>i<5?norm(i,(i+2)%5):norm((i+3)%5,(i+4)%5));
 const orbit=new Map;
 function rec(l,used){if(l.length===5){const V=L.map(x=>{const [a,b]=x.split(",").map(Number);return L.indexOf(norm(l[a],l[b]));});const e=E.map(([a,b])=>E.findIndex(([i,j])=>norm(i,j)===norm(V[a],V[b])));if(e.some(x=>x<0))throw Error("bad automorphism");
 const m=cs[0].flatMap(i=>cs[1].map(j=>norm(e[i],e[j]))).sort(),key=m.join(";");if(!orbit.has(key))orbit.set(key,{m,l});return;}for(let i=0;i<5;i++)if(!(used>>i&1))rec([...l,i],used|1<<i);}
 rec([],0);const opts=[...orbit.values()],repairs=[...new Set(opts.flatMap(o=>o.m))];const ids=new Map(repairs.map((e,i)=>[e,i]));const by=repairs.map((e,i)=>opts.map((o,j)=>o.m.includes(e)?j:-1).filter(i=>i>=0));const bm=opts.map(o=>o.m.reduce((a,r)=>a|1n<<BigInt(ids.get(r)),0n));

 let calls=0, full=(1n<<BigInt(repairs.length))-1n;
 const pc=n=>{let k=0;while(n){n&=n-1n;k++;}return k;};
 function solve(k){const forbid=new Map;
 function dfs(left,k){calls++;if(!left)return [];if(k===0||pc(left)>4*k||((forbid.get(left)||0)>=k))return;
  let t=null;for(let i=0;i<repairs.length;i++)if(left>>BigInt(i)&1n){const cand=by[i].filter(j=>pc(left&bm[j])>=pc(left)-4*(k-1));if(!cand.length){forbid.set(left,k);return;}if(t===null||cand.length<t.length)t=cand;}
  t.sort((a,b)=>pc(left&bm[b])-pc(left&bm[a]));for(const j of t){const a=dfs(left&~bm[j],k-1);if(a)return [j,...a];}forbid.set(left,k);}
  // Transitivity allows fixing one chart.
  const a=dfs(full&~bm[0],k-1);return a&&[0,...a];}
 let sols=[];for(let k=15;k<=20;k++){let sol=solve(k);sols.push([k,calls,sol?.map(x=>opts[x])]);if(sol)break;}
 return {cs,L,optionCount:opts.length,repairs:repairs.length,sols};};
console.log(JSON.stringify(atlas(p,E)));
```
