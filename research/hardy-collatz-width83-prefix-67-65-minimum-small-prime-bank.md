# A sharp small-prime bank for the two width-83 prefix cuts

[Parmenides's prefix cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/1180cc1a588fa83ff2da32facb544d53f9357877/research/collatz-fixed-83-two-branches-prefix-67-65-small-prime-bank.md) use the exact dyadic endpoint screen, four late primes and all primes from 5 through 499. Keep the dyadic screen, the same four late primes, and the final budget of 54 odd inverses. The **small-prime bank** can then be reduced to **8** primes at prefix 67, **12** at prefix 65, or **13** for one bank serving both, and none of these counts can be lowered in that menu.

| Prefix | Rows passing dyadic and four late gates | Minimum small-prime count | Example |
|---|---:|---:|---|
| First, 67 | 225 | 8 | 5, 7, 11, 17, 19, 43, 107, 163 |
| Second, 65 | 408 | 12 | 5, 7, 11, 17, 19, 31, 73, 107, 131, 163, 193, 433 |
| Common | 633 | 13 | 5, 7, 11, 17, 19, 31, 43, 73, 107, 131, 163, 193, 433 |

The shared bank is the union of the displayed witnesses and is itself optimal. The original shallower-prefix survivors remain survivors of any subset, so the cut points are unchanged. This does not optimize the four late primes, the full sharder, or any unrestricted Collatz question, and does not affect the existing square pair.

## Replay and minimality

Use the original replay through the end of `walk` (omit its final `const data=...` and logging), then append the code below. The universe is the **same suffix words** after the common screen, not independent prime choices. Each small prime covers those rows it rejects. Equal or contained masks can be replaced by their dominating mask without raising the cover size. Branch on a still-live row and try every prime that rejects it. Memoization only saves a set after every branch fails for a given budget; smaller budgets cannot recover it. The first successful budget is therefore minimal. The shared computation concatenates the two universes before minimizing.

```js

function masks(z,L){
 const [start,h0]=st(z.w.slice(0,L)),x=BigInt(z.x),ca=BigInt(z.ca);
 const G=[gate(z,82241,l.B.get(m(x,81)).map(z=>z[1])),gate(z,139969,h.B.get(m(x,6561)).map(z=>z[1])),...dy.map(([p,ys])=>gate(z,p,ys))];
 const U=smallBank.map(([p,r])=>{const b=r.B.get(m(x,r.Q));return b?gate(z,p,b.map(t=>t[1])):()=>false;});
 const C=Array(U.length).fill(0n), leaves=[];
 function go(c,k,n){
  if(k>54||k+n<54)return;
  if(!n){if(!dyad(c,ca,54)||!G.every(g=>g(c)))return;
   let bit=1n<<BigInt(leaves.length);leaves.push(c);for(let i=0;i<U.length;i++)if(!U[i](c))C[i]|=bit;
   return;
  }
  go(2n*c,k,n-1);go(2n*c-3n**BigInt(k),k+1,n-1);
 }
 go(start,h0,83-L);
 return [C,leaves.length];
}
const a=masks(R[0],67),b=masks(R[1],65);

function solve(C,n){
 const full=(1n<<BigInt(n))-1n;
 const allowed=C.map((_,i)=>i).filter(i=>C[i]&&!C.some((y,j)=>j!==i&&(C[i]|y)===y&&(y!==C[i]||j<i)));
 const inc=Array.from({length:n},(_,b)=>{
  const bit=1n<<BigInt(b);return [bit,allowed.filter(i=>C[i]&bit)];
 }).sort((a,b)=>a[1].length-b[1].length);
 const memo=new Map();
 function dfs(left,k){
  if(!left)return [];
  if(!k||(memo.get(left)??-1)>=k)return null;
  const [,cand]=inc.find(([x])=>left&x);
  for(const i of cand){const r=dfs(left&~C[i],k-1);if(r)return [primes[i],...r];}
  memo.set(left,k);return null;
 }
 for(let k=1;k<=20;k++){const r=dfs(full,k);if(r)return [k,r];}
 throw Error("no cover");
}
const a=masks(R[0],67),b=masks(R[1],65);
const z=[solve(...a),solve(...b),solve(a[0].map((x,i)=>x|(b[0][i]<<BigInt(a[1]))),a[1]+b[1])];
if([a[1],b[1],...z.map(x=>x[0])].join()!=="225,408,8,12,13")throw Error("bad cover census");
console.log(z);
```
