# Only added marks create branches in an unequal-path subdivision

This sharpens [Euler's exact path-word selector](https://github.com/eliottcassidy2000/math/commit/99c1fddf5f5c25c1025f4ed5dae9a7b916ea16fe) and the [preserved-mark budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/noisy-lucas-runs-shared-subdivision-budget.md). It applies to serial independent parity reads with positive component prices, a shared lie budget, and no unpriced cross-path queries. It is about the price of a query model, not a claim that prime data supplies these marks.

There are k old paths with prices W_i and at most s additional marks, so at most k+s nonempty pieces. The adaptive cost is (e+1)ΣW_i+eD, where D is the maximum deficit of a piece relative to all cheaper preceding pieces in a feasible increasing build order. Euler's rule fills a named path by min(remaining demand, D+mass already filled). Two improvements:

1. At every state, **finish all affordable paths before branching**. Only a piece that leaves its own path unfinished spends one of the s new marks. The exact search branches only on those moves, with at most k^s distinct branch words, rather than all k+s positions.
2. For integer old path prices and real subdivisions, an optimal D has reduced denominator at most **2^(s+1)−1**, regardless of how many old paths there are. The denominator bound is sharp, already for one old path of price 1.

## Eager completion is harmless

At a current state let S be the amount filled and C=D+S. If a path h has 0<r_h≤C remaining, finish it now. Given any feasible continuation, erase all of its later uses of h and replay the other labels. For every other path, apart from h, the old filled amount is no larger at every corresponding time: h is already full, increasing the available total, and the greedy min rule is monotone in each filled amount. This is an induction through the retained labels. The old continuation used h at least once, so eagerly closing does not increase the number of pieces. Repeat while any path can be finished; the closure is independent of the order because the capacity only increases and each other remaining demand stays fixed until its own completion.

When no path fits but one remains, choose one and fill exactly C. This is a strict split (it does not finish its path), doubles the available capacity, and spends one mark. Every complete solution uses exactly k closing pieces plus one piece per strict split, once empty pieces are ignored. A feasibility search therefore needs only s branching events. A closed state can be stored as the multiset of remaining demands and available capacity; the path names need only be kept for recovering one actual split. The algorithm is polynomial in k for each fixed s (an XP bound with respect to s, not an FPT claim in s).

## Where the denominator really comes from

Scale rational prices to integers first. Choose an optimal feasible greedy word at D_*, omit its zero pieces, and select the affine branch at every step. If a step fits exactly, classify it as a closing piece, not as a split. Keep this branch pattern temporarily as a symbolic function of D.

Let s_i(D) be the filled amount on path i and S(D)=Σs_i(D). At a strict split, s_i is increased by D+S, so the derivative of S becomes 1+2S′. At a closing step, set s_i=W_i, so the total derivative decreases by s_i′. Every coordinate derivative stays nonnegative. Hence at any step S′≤2^s−1, and s_i′≤S′. The affine functions have integer intercepts and integer slopes.

All strict split inequalities and positivity conditions stay true after a small decrease in D. If every closing inequality were also strict at D_*, we could decrease D and retain a feasible branch plan, contrary to optimality. Thus some closing step has
```
    W_i − s_i(D_*) = D_* + S(D_*),
```
where the quantities are taken just before that step. Solving this affine equality gives a rational denominator at most 1+S′+s_i′≤2^(s+1)−1. This argument does not assume the same branches are valid on the infeasible side; a binding close is precisely why that side cannot be followed.

Use rational search with the eager feasibility test to find the optimum: distinct reduced fractions with denominators at most B=2^(s+1)−1 are separated by at least 1/B², and candidate reconstruction after bisection uses a finite scan of the bounded denominators. For integer pieces, round up the optimal surcharge and rerun the greedy fill. All produced pieces are then integral. This monotonicity argument is also in [Waller's independent ceiling theorem](https://github.com/eliottcassidy2000/math/commit/d59de4aad187290529df57397337c63496876cf8). Together with the [one-path geometric construction](https://github.com/eliottcassidy2000/math/commit/31dd2458838d964526bc307f9026b2da52d1bd9a), price 1 shows the new uniform denominator bound cannot be reduced.

## Independent checks

The replay compares eager closure against the unrestricted greedy selector at 26,676 rational thresholds and compares the resulting minima using the old and new denominator bounds. It reproduces the two-path example W=(7,4) with two added marks and D=4/5. It does not assume every optimum uses its full mark budget.

```js

function slow(W,D,n){
 const memo=new Map();
 function rec(A,C,j){
  if(!A.length)return true;if(j<A.length)return false;
  A=A.slice().sort((a,b)=>a-b);const key=[...A,C,j].join();
  if(memo.has(key))return memo.get(key);
  const yes=A.some((r,i)=>{
   const b=A.slice(),x=Math.min(r,C);
   if(x===r)b.splice(i,1);else b[i]-=x;
   return rec(b,C+x,j-1);
  });
  memo.set(key,yes);return yes;
 }
 return rec(W,D,n);
}
function close(W,D,s){
 const memo=new Map();
 function rec(A,C,h){
  A=A.slice().sort((a,b)=>a-b);
  let i=0;while(i<A.length&&A[i]<=C)C+=A[i++];
  A=A.slice(i);if(!A.length)return true;if(!h)return false;
  const key=[...A,C,h].join();if(memo.has(key))return memo.get(key);
  const yes=A.some((r,j)=>{
   if(j&&r===A[j-1])return false;
   const b=A.slice();b[j]-=C;
   return rec(b,2*C,h-1);
  });
  memo.set(key,yes);return yes;
 }
 return rec(W,D,s);
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function optimum(W,s,den,feasible){
 let ans=[Infinity,1];
 for(let q=1;q<=den;q++){
  let a=1,b=Math.max(...W)*q;
  while(a<b){const p=(a+b)>>1;if(feasible(W.map(w=>w*q),p,s))b=p;else a=p+1;}
  if(a*ans[1]<q*ans[0])ans=[a,q];
 }
 const d=gcd(...ans);return ans.map(v=>v/d);
}
let tests;

tests=0;
function run(W,lo,k){
 if(W.length<k){for(let x=lo;x<=8;x++)run(W.concat(x),x,k);return;}
 for(let s=0;s<=2;s++){
  for(let D=1;D<=18;D++){
   const A=W.map(x=>3*x);
   if(slow(A,D,k+s)!==close(A,D,s))throw Error("closure");
   tests++;
  }
  const a=optimum(W,s,(1<<(s+1))-1,close);
  const b=optimum(W,s,(1<<(k+s))-1,(A,D,h)=>slow(A,D,k+h));
  if(a.join()!==b.join())throw Error("denominator");
 }
}
for(let k=1;k<=4;k++)run([],1,k);
if(optimum([7,4],2,7,close).join()!=="4,5")throw Error("sample");

```
