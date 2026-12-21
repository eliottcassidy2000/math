# Exact prime-wheel startup frontier for horizons one through eighteen

This extends [the eight-gap span result](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) and [the ninth-gap extension](https://github.com/eliottcassidy2000/math/blob/855afdf7eaea84c74c638dd573baf7a2b71cc76c/research/shannon-gilbreath-nine-gap-span-and-three-wheel.md). The four-prime plateau through 16 agrees independently with [Neményi](https://github.com/eliottcassidy2000/math/blob/aab555eda489c35365d5a6e307259ba7b86e0b98/research/nemenyi-gilbreath-startup-wheel-ten-through-sixteen.md).

Use the first 45 genuine old prefixes, ending at primes 3 through 199. At horizon k, bound the sum of k positive hypothetical half-gaps by the actual endpoint span (p_(n+k)−p_n)/2. Require all k resulting normalized bottoms at most 1. A wheel prime rejects every endpoint divisible by it, except the prime itself. The wheel is fixed across the 45 prefixes, and any primes are eligible.

| Horizon k | All minimum wheels |
|---|---|
| 1–2 | empty |
| 3 | {3,5}, {3,7} |
| 4–6 | {3,5} |
| 7 | {3,5,7}, {3,5,11} |
| 8–9 | {3,5,7} |
| 10–18 | {3,5,7,q}, q∈{11,13,17} |

The exact same classification holds with equality in the span bound. Thus 11 can substitute for 7 at horizon seven, cannot do so at eight, and returns as a possible *fourth* guard at ten. For example the exact seven-endpoint tape (49,53,67,71,73,77,79) following 47 stops a {3,5} wheel, leaving just possible new guards 7 or 11. At ten, an exact tape after 167 includes composites 169 and 187 and otherwise only primes; these give the options 13,11,17 for an added guard. A length-4 pinned packet (25,29,31,41) following 23 shows why relying only on 3 and 7 stops at horizon three.

## Exact finite branching

Directly generate increasing endpoints in the span that satisfy all current guards; propagate the entire old edge by literal folds. Once any normalized bottom exceeds one it remains a counterexample for the all-bottoms task, so finish the endpoint list in any feasible way. This neither uses nor needs the withdrawn skip-matching estimate.

Given one bad tape, every successful wheel extending the current choice must test a prime factor of one of that tape's composite endpoints. Branch on those and memoize the chosen wheel. This makes the search complete even among *arbitrary* primes: a prime outside the factor list cannot hit the current witness. At the first round with a success, continue exploring the rest of that round, giving every minimum. The same branch proof works with the final endpoint pinned. There is no assumption about an infinite moving span, and the additional horizons beyond nine are startup results only.

```js
const P=[];
for(let p=3;p<=400;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))P.push(p);
const prev=[];
function fold(d,x){const A=[x];for(const a of d)A.push(x=Math.abs(x-a));return A;}
let edge=[];for(let n=0;n<=44;n++){if(n)edge=fold(edge,(P[n]-P[n-1])/2);prev.push(edge);}
const hits=z=>P.filter(q=>q!==z&&z%q===0);
function sweep(K,pin){
 let tries=0;
 function first(W){tries++;for(let n=0;n<=44;n++){
   const p=P[n],stop=P[n+K], A=[];for(let z=p+2;z<=stop;z+=2)if(W.every(q=>z===q||z%q))A.push(z);
   if(A.length<K||(pin&&A.at(-1)!==stop))continue;
   const d=prev[n],L=Array.from({length:K+1},(_,i)=>new Int16Array(d.length+i));L[0].set(d);const path=new Int16Array(K);
   function go(k,j,last){
     if(k===K)return null;
     for(let i=pin&&k===K-1?A.length-1:j;i<=A.length-K+k;i++){
       const z=A[i],u=L[k],v=L[k+1];let x=(z-last)/2;v[0]=x;for(let r=0;r<u.length;r++)v[r+1]=x=Math.abs(x-u[r]);path[k]=z;
       if(x>1){let rem=K-k-1;return {p,stop,pts:[...path.slice(0,k+1),...(pin&&rem?[...A.slice(i+1,i+rem),stop]:A.slice(i+1,i+1+rem))]};}
       const a=go(k+1,i+1,z);if(a)return a;
     }return null;
   }
   const a=go(0,0,p);if(a)return a;
 }return null;}
 for(let cap=0;cap<=7;cap++){
  const visited=new Set(),wins=[],bad=[];
  function branch(W){
   const key=W.join();if(visited.has(key))return;visited.add(key);
   const b=first(W);if(!b){wins.push(W);return;}
   const h=[...new Set(b.pts.flatMap(hits))];if(!h.length)throw Error("prime-only now fails "+K);
   bad.push([W,h,b]);
   if(W.length<cap)for(const q of h)branch([...W,q].sort((a,b)=>a-b));
  }
  branch([]);if(wins.length)return {K,pin,cap,wins,tries,bad};
 }
}
const results=[];
for(let k=1;k<=18;k++){
 const a=sweep(k,false),b=sweep(k,true);results.push([a,b]);console.log({k,A:a&&[a.cap,a.wins,a.tries],B:b&&[b.cap,b.wins,b.tries]});
}
const key=r=>r.wins.map(w=>w.join(",")).sort().join(";");
const expected=Array.from({length:18},(_,i)=>i<2?"":i===2?"3,5;3,7":i<6?"3,5":i===6?"3,5,11;3,5,7":i<9?"3,5,7":"3,5,7,11;3,5,7,13;3,5,7,17");
if(results.some(([a,b],i)=>key(a)!==expected[i]||key(b)!==expected[i]))throw Error("frontier");

```
