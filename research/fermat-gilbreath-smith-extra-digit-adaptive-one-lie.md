# One extra prime-label digit: exact adaptive cost against one lie

Use [Littlewood's higher-label-digit profiles](https://github.com/eliottcassidy2000/math/commit/c9e07606fdaacdf504b8418615cbe8b23cc0299d): h passes the raw equations mod p², the observer can read distinct prime labels mod 8 or mod 9, and the target is still the divided tie mod p, not promoted to mod p². Then:

| Chamber | exact adaptive reads with one lie | exact fixed reads |
|---|---:|---:|
| Smith 4, labels mod 8, target mod 2 | **7** | 8 |
| Smith 9, labels mod 9, target mod 3 | **6** | 6 |

Both adaptive optima admit an opener at name 0. Feedback saves one read only in the binary chamber.

The state has two bitsets: U of profiles with the lie still unspent, V with it spent. If a query's honest reply class is Q, the next state is U'=U∩Q and V'=(U\Q)∪(V∩Q). A state may stop exactly when all live profiles agree on the verdict. In one remaining query, if U contains both verdicts, no query can distinguish them: every profile in U survives every answer. Otherwise the same transition tests the one-query finish. For several queries, choose one fresh name for which every possible reply has a winning smaller state. For a nonunit or any reply outside the honest alphabet, the surviving profiles are just U with its lie spent. These are contained in the live possibilities of every valid honest-alphabet branch with at least as much allowance, so those out-of-alphabet replies need no separate search. This policy is for distinct names and one independent whole-report lie.

## Replay

Load `prof` and `packets` from the linked source. The recurrence tests all bounded decision trees, not only balanced queries. It rejects depths 1 through 6 and accepts depth 7 at p=2, and rejects depths 1 through 5 and accepts depth 6 at p=3. In the deterministic ordering shown it expands 10,295 and 16,882 nonterminal memo states across the respective searches.

```js
function decision(o,maxD){
 const A=prof(o,2),n=A[0][0].length,p=o.p,full=(1<<n)-1, all=(1n<<BigInt(A.length))-1n;
 let yes=0n, Q=Array.from({length:n},()=>new Map());
 for(let i=0;i<A.length;i++){let b=1n<<BigInt(i);if(A[i][2]%p===0)yes|=b;for(let j=0;j<n;j++){const a=A[i][0][j];Q[j].set(a,(Q[j].get(a)??0n)|b);}}
 const no=all^yes, memo=new Map();
 let nodes=0;
 function f(u,z,M,d){
  const w=u|z;
  if(!(w&yes)||!(w&no))return 0;
  if(d===0)return -1;
  const key=[u.toString(36),z.toString(36),M,d].join("|");if(memo.has(key))return memo.get(key);
  nodes++;
  let ans=-1;
  if(d===1){if(!((u&yes)&&(u&no))) for(let j=0;j<n;j++)if(M>>j&1){
    if([...Q[j].values()].every(q=>{let ww=(z&q)|u;return !(ww&yes)||!(ww&no)})){ans=j+1;break;}
  }}
  else for(let j=0;j<n;j++)if(M>>j&1){
   const N=M^(1<<j),branch=[];
   for(const q of Q[j].values()){const v=u&q,y=(u^v)|(z&q);let w0=v|y;if((w0&yes)&&(w0&no))branch.push([v,y]);}
   branch.sort((a,b)=>b[0]>a[0]?1:b[0]<a[0]?-1:0);
   if(branch.every(([v,y])=>f(v,y,N,d-1)>=0)){ans=j+1;break;}
  }
  memo.set(key,ans);return ans;
 }
 const result=[];for(let d=1;d<=maxD;d++){const z=f(all,0n,full,d);result.push([d,z,nodes]);if(z>=0)break;}
 return {p,nodes,result};
}
console.log(decision(packets[0],7),decision(packets[1],6));
```
The true chambers come from consecutive primes; the alternative profiles of the observer are modular aliases. Promoting the target to mod p² still makes one lie impossible, as proved in the linked source.
