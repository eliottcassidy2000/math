# The third price at every shift-first six-chunk corner

Extend the [clean two-shift counting certificate](https://github.com/eliottcassidy2000/math/blob/611e81c63949ce86ce5bbcf3f6373acd3dca38e2/research/gilbreath-six-chunk-two-shift-prime-label-price.md) to the three erasure corners of the [full shift–ceiling frontier](https://github.com/eliottcassidy2000/math/blob/c81fe1953b87f37f369174e9446cab5becd02322/research/gilbreath-six-chunk-shift-ceiling-pareto-frontier.md). Work on exactly the 62 surviving words. First minimize the number of common read shifts, then the prime ceiling, then the number of distinct prime labels. At each such corner the selected shifts are unique, and losing e labels means each word needs e+1 distinct selected proper veto primes.

| Erasures | Shifts | Ceiling | Forced labels by propagation | Minimum labels | Exactly this many optimal banks |
|---:|:---|---:|---:|---:|---:|
| 0 | 80, 144 | 5209 | 13 | 23 | 128 |
| 1 | 120, 144 | 211906789 | 16 | 68 | 6501323243520000 |
| 2 | 0, 144, 222 | 15394087 | 23 | 89 | 70998577643520000000 |
| 3 | 54, 68, 270 | 1523266429 | 39 | 140 | 125406234494160076800000000000000 |

The large third cost is real: moving from two to three shifts at the three-erasure corner does not make the prime set small; the optimal solution uses **140 named primes**. These numbers concern only this finite instance.

## Why exact counting is short

Whenever an unfinished word has as many remaining allowed labels as its residual demand, all those labels are forced. On the rest, form the incidence graph of unfinished words and unused labels and take its connected components. Minimum sizes add; counts multiply. In a component a label adjacent to one word is private. Enumerate only the labels shared by at least two unfinished words. Once those choices are made, each word must fill its exact remaining deficit privately, giving a binomial count; there is no further search across private names.

For a branch bound, if k shared labels still get selected, the aggregate residual deficit can drop by no more than the sum of the k largest current gains, and each word retains at least its present deficit minus all its incident remaining shared labels. Thus the minimum over k of their combined lower bounds is safe. Branches that tie the incumbent must stay for the bank count. At the three-erasure corner the largest component has 42 words and 24 shared labels; the gain/deficit bound explores just 52 nodes on it.

## Replay

Use E,H and maps from the [factor-generation prefix](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md). The same procedure can be applied to any exact member of the shift–ceiling frontier.
```js

function optComponent(R,D,forced,c){
 const mem=new Set(forced),K=c.ids.map(i=>D[i]), occ=c.ps.map(p=>[p,c.ids.flatMap((u,i)=>R[u].includes(p)?[i]:[])]);
 const pair=occ.filter(z=>z[1].length>=2).sort((x,y)=>y[1].length-x[1].length||x[0]-y[0]),priv=c.ids.map((_,i)=>occ.filter(z=>z[1].length===1&&z[1][0]===i).map(z=>z[0]));
 const rem=Array.from({length:pair.length+1},()=>new Int16Array(K.length));
 for(let j=pair.length-1;j>=0;j--){rem[j].set(rem[j+1]);for(const i of pair[j][1])rem[j][i]++;}
 function choose(n,r){if(r>n)return 0n;let x=1n;for(let i=1;i<=r;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;}
 let best=Infinity,count=0n,w=null,nodes=0;
 function go(j,sel){
  nodes++;let sum=0, unavoidable=0,sharedMust=0;for(let i=0;i<K.length;i++){if(K[i]>priv[i].length+rem[j][i])return;sum+=K[i];unavoidable+=Math.max(0,K[i]-rem[j][i]);sharedMust=Math.max(sharedMust,K[i]-priv[i].length);}
  const gains=[];for(let l=j;l<pair.length;l++)gains.push(pair[l][1].reduce((s,i)=>s+(K[i]>0?1:0),0));
  gains.sort((a,b)=>b-a);let bnd=Infinity,g=0;for(let k=0;k<=gains.length;k++){if(k>=sharedMust)bnd=Math.min(bnd,k+Math.max(sum-g,unavoidable));g+=gains[k]||0;}
  if(sel.length+bnd>best)return;
  if(j===pair.length){let n=1n;for(let i=0;i<K.length;i++)n*=choose(priv[i].length,K[i]);if(!n)return;
   if(sel.length+sum<best){best=sel.length+sum;count=0n;w=[...sel,...priv.flatMap((x,i)=>x.slice(0,K[i]))].sort((x,y)=>x-y);}count+=n;return;}
  const W=pair[j][1].filter(i=>K[i]>0);
  if(W.length){for(const i of W)K[i]--;go(j+1,[...sel,pair[j][0]]);for(const i of W)K[i]++;}
  go(j+1,sel);
 }
 go(0,[]);return {best,count:count.toString(),nodes,w};
}

function solveR(R,d){
 let D=R.map(()=>d),F=new Set(),change=true;
 while(change){change=false;for(let i=0;i<R.length;i++){if(!D[i])continue;const A=R[i].filter(p=>!F.has(p));if(A.length<D[i])return null;if(A.length!==D[i])continue;for(const p of A){F.add(p);for(let j=0;j<R.length;j++)if(D[j]&&R[j].includes(p))D[j]--;change=true;}}}
 let todo=R.map((_,i)=>i).filter(i=>D[i]),C=[];
 while(todo.length){const q=[todo.shift()],ps=new Set();for(let t=0;t<q.length;t++){for(const p of R[q[t]])if(!F.has(p))ps.add(p);const same=todo.filter(i=>R[i].some(p=>ps.has(p)));q.push(...same);todo=todo.filter(i=>!same.includes(i));}C.push({ids:q,ps:[...ps].sort((a,b)=>a-b)});}
 let U=[...F],n=1n,best=F.size,nodes=0;
 for(const c of C){const z=f(R,D,F,c);best+=z.best;n*=BigInt(z.count);nodes+=z.nodes;U.push(...z.w);}
 return {forced:F.size,best,count:n.toString(),nodes,W:U.sort((a,b)=>a-b)};
}
const f=optComponent;
for(const [d,cap,hs,want,cnt] of [
[1,5209,[80,144],23,"128"],
[2,211906789,[120,144],68,"6501323243520000"],
[3,15394087,[0,144,222],89,"70998577643520000000"],
[4,1523266429,[54,68,270],140,"125406234494160076800000000000000"]
]){
 const P=[...maps[0].keys()].filter(p=>p<=cap);
 const A=E.map(n=>P.filter(p=>hs.some(h=>n+h>p&&(n+h)%p===0)));
 const z=solveR(A,d);
 if(z.best!==want||z.count!==cnt)throw Error("bank census");
 console.log(d,z.best,z.count,z.W);
}
```
Three archive lenses: [isolated Rule 30 detours](https://github.com/eliottcassidy2000/math/commit/a0e869e71661da22e4ee82bf4ae44470806fdb2e) separate secondary contributions after removing forced small pieces; [Erdős–Straus partner forests](https://github.com/eliottcassidy2000/math/commit/3c226a51717d113d1a66873e5442396d270348c0) preserve the actual partner labels; [cool prime islands](https://github.com/eliottcassidy2000/math/commit/9b86c42b83a8b3e8fa61790f6d91454f808007d6) distinguish a finite internal calculation from control of the surrounding true prime row.
