# Six bridge destinations suffice, and three marked reads can choose a bridge at the five-round deadline

Turn the [one-crossing span-498 metric](https://github.com/eliottcassidy2000/math/blob/00a77e1acbb5aa45fef673114efd9ee61e72fea0/research/gilbreath-span-498-one-crossing-optimal-time.md) into two decision problems. Freeze the published seed and allow exactly one crossing between pair components, otherwise allowing single and paired moves. A gateway here is a **new-side assignment** at the end of the crossing, not a preselected crossing edge. After selecting it, the final pair path may depend on the destination. The deadline is five total rounds.

1. For a menu selected before the destination is known, and with full information to choose from it, the minimum menu size is **six**. There are **19** optimal menus.
2. For a fixed clean residue bank that must select a gateway among all 90 using only its readings of the destination, the minimum is **four** without the hole. The only optimal banks are {97,101,107,137} and {101,107,127,137}.
3. With a correct hole supplied, the minimum is **three**, uniquely {101,107,127}. This is cheaper than the [five reads for full assignment recovery](https://github.com/eliottcassidy2000/math/blob/ed4a29bac2dd53b732e4359d9c1778dcbf9b34ef/research/weil_gilbreath_span_498_sharp_residue_read_budgets.md). Neither optimum claims that the smallest read bank and smallest gateway menu can be attained simultaneously.

Let a(g) be the cheapest old-side route plus one crossing to g. The destinations reachable through g by the deadline are exactly the pair-ball of radius 5−a(g) about g. The menu problem is therefore set cover by those balls. In the exhaustive recursion, branch over every ball containing a currently uncovered destination; no cover is lost. For a residue bank, assign the *same* gateway to every member of a read fiber. A bank works iff every fiber fits in at least one such ball. This is a common-witness test, not coverage of the fiber by the union of separately available balls.

The [Catalan subset profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md) give a parallel exact forward cost on partial certificates. The [marked norm register](https://github.com/eliottcassidy2000/translations/blob/main/dirichlet-grh/prime-knot-and-midpoint-register.md) is a separate case where which information matters depends on the decision. The [wheel-11 clean/reset gap](https://github.com/eliottcassidy2000/each-problem/blob/78a99b969e713d077edfb4e032d4f8c07999dfa0/gilbreath/wheel-eleven-clean-reset-versus-sparse-edits.md) explains why the route condition cannot be traded for a sparse unrestricted edit count. No actual prime occurrence is asserted.

## Replay

Take the [pinned triple enumerator](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/research/gilbreath-span-498-full-triple-closure.md) through the definition of G and add:

```js
const n=states.length, K=q.length-n;
const pair=rows.map(r=>[...r[1].keys(),...r[2].keys()].map(s=>ind.get(s)));
function dist(seed){
 const d=new Int16Array(q.length).fill(99),w=[seed];d[seed]=0;
 for(let i=0;i<w.length;i++)for(const j of pair[w[i]])if(d[j]===99){d[j]=d[w[i]]+1;w.push(j)}
 return d;
}
const d0=dist(0), gate=new Map(), h=new Int16Array(q.length);
for(let i=0;i<q.length;i++)for(let k=1;k<=3;k++)for(const [t,z] of rows[i][k]){
 const j=ind.get(t);h[j]=z;
 if(k===3&&i<n&&j>=n)gate.set(j,Math.min(gate.get(j)??99,d0[i]+1));
}
const bit=Array.from({length:K},(_,j)=>1n<<BigInt(j)),F=(1n<<BigInt(K))-1n;
const A=[...gate].map(([g,c])=>{const d=dist(g);
 return bit.reduce((s,b,i)=>s|(d[i+n]+c<=5?b:0n),0n);
});
const inv=bit.map(b=>A.flatMap((a,j)=>a&b?[j]:[])),seen=new Set();
let best=7,cnt=0;
function search(m,L){
 const key=L.slice().sort((a,b)=>a-b).join();
 if(seen.has(key))return;seen.add(key);
 if(m===F){if(L.length<best){best=L.length;cnt=0}cnt++;return}
 if(L.length>=best)return;
 let opt=null;
 for(let i=0;i<K;i++)if(!(m&bit[i])&&(!opt||inv[i].length<opt.length))opt=inv[i];
 for(const j of opt)search(m|A[j],[...L,j]);
}
search(0n,[]);
const cols=P.map((p,j)=>[p,j]).filter(([,j])=>q.slice(n).some(s=>s[j]!==q[n][j]));
function route(marked){
 let z=cols.length+1,L=[];
 for(let m=0;m<1<<cols.length;m++){
  const J=cols.filter((_,i)=>m>>i&1);if(J.length>z)continue;
  const f=new Map();
  for(let j=n;j<q.length;j++){
   const k=[...(marked?[h[j]]:[]),...J.map(([,i])=>q[j].charCodeAt(i))].join();
   f.set(k,(f.get(k)??0n)|bit[j-n]);
  }
  if([...f.values()].some(b=>!A.some(a=>(b&a)===b)))continue;
  if(J.length<z){z=J.length;L=[]}
  L.push([J.map(([p])=>p),f.size]);
 }
 return [z,L];
}
const ans=[best,cnt,route(false),route(true)];
if(JSON.stringify(ans)!=="[6,19,[4,[[[97,101,107,137],181],[[101,107,127,137],243]]],[3,[[[101,107,127],306]]]]")throw Error(JSON.stringify(ans));
```
