# Which endpoint templates have the strongest local prime density?

[Weil's stride-eight endpoint census](https://github.com/eliottcassidy2000/math/blob/86f2375fe2d2ec46518bd3276028efd9b7e08010/research/gilbreath-stride-eight-fourteen-actual-primes-and-extremal-template-census.md) finds 136 admissible 27-mark templates and 24 nearest-neighbor 25-mark templates. Admissibility only tests whether each prime leaves at least one possible start. The exact size of that surviving set gives a strict ranking and a small way to recover the winners.

| Endpoint menu | Distinct singular-series values | Largest/smallest (exact) | Fewest prime factors needed to select the complete winning reflection pair |
|---|---:|---:|---:|
| 27 marks, unrestricted jumps | 66 | 2640569625/490952704 ≈ 5.37846 | 2 |
| 25 marks, no direct 0↔4 jumps | 12 | 255816/70525 ≈ 3.62731 | 3 |

For length 27 the *only* two-prime banks that select the full winning pair by their product are {11,31}, {11,47}, {11,59}, {31,43}. For length 25 the *only* optimal three-prime banks are {11,13,19}, {11,19,53}, {13,29,89}, {13,31,89}. In either menu the full maximum is a unique pair up to reflection. One representative offset word for each:
```
27: 2,4,4,0,0,2,0,4,4,2,4,2,2,0,2,2,0,2,0,0,4,2,4,4,0,0,2
25: 0,2,2,4,4,2,4,2,2,0,2,0,0,2,0,0,2,2,4,4,2,4,2,2,4
```
In the unrestricted menu the winner uses 18 changes and four full jumps, but its score is still exactly 42/17 times the poorest score at that same switch/jump profile. Thus the sieve ranking is not determined by motion counts. In the nearest-neighbor menu all candidates have 16 changes to begin with.

## Why a finite score ranks the full series

For a translated set H of n addresses let ν_p(H) be its number of residues mod p. The prime-tuple singular series is ∏_p (1−ν_p/p)/(1−1/p)^n. If p exceeds the largest possible span 212, every H in these menus has ν_p=n, so their local factors are identical. At smaller p any factors independent of H cancel in the ratio. Thus for either fixed-size menu one may compare the integers ∏_{p≤212}(p−ν_p), using no analytic approximation. A sub-bank comparison uses just that subproduct, taking strict dominance over all templates outside the winning pair. The exhaustive certificate scans all prime subsets of the first feasible size and verifies none at smaller size.

This is also the conditional ranking for exact consecutivity under the full Hardy–Littlewood tuple asymptotic. For any one skipped integer position, the extended tuple is either inadmissible (only finitely many simultaneous hits), or has one extra prime requirement and hence an asymptotic of order at most X/(log X)^(n+1). Subtracting the finite union over all skipped positions does not change the leading constant of the selected tuple. Without that conjecture the integer sieve ranks templates only. It does not supply new actual prime runs or settle the Gilbreath wall.

## Replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2};
const P=Array.from({length:213},(_,i)=>i).filter(prime);
const gcdBig=(a,b)=>b?gcdBig(b,a%b):a;
function run(n,near){
 const words=new Map();
 for(let a=0;a<105;a++){
  const m=Array.from({length:n},(_,j)=>[0,2,4].filter(e=>gcd(a+8*j+e,105)===1));
  if(m.some(x=>!x.length))continue;
  function dfs(w){
   const j=w.length;
   if(j<n){for(const e of m[j])if(!near||!j||Math.abs(e-w[j-1])<=2)dfs([...w,e]);return;}
   const x=w.map((e,i)=>8*i+e-w[0]);
   const s=P.map(p=>p-new Set(x.map(z=>z%p)).size);
   if(s.every(v=>v>0))words.set(x.join(),{s,x,w,S:s.reduce((b,c)=>b*BigInt(c),1n)});
  }
  dfs([]);
 }
 const A=[...words.values()].sort((x,y)=>x.S>y.S?-1:x.S<y.S?1:0);
 const W=A.filter(x=>x.S===A[0].S);
 if(W.length!==2||W[0].x.map(a=>W[0].x.at(-1)-a).reverse().join()!==W[1].x.join())throw Error("reflection orbit");
 const rest=A.filter(x=>x.S!==A[0].S),top=A[0].s,min=A.at(-1).S,g=gcdBig(A[0].S,min);
 const good=I=>rest.every(x=>I.reduce((a,i)=>a*top[i],1)>I.reduce((a,i)=>a*x.s[i],1));
 const prefix=[];
 function test(k,I,j){
   if(I.length===k){if(good(I))prefix.push(I.map(x=>P[x]));return}
   for(let i=j;i<=P.length-(k-I.length);i++)test(k,[...I,i],i+1);
 }
 for(let k=1;!prefix.length&&k<=3;k++)test(k,[],0);
 return [A.length,new Set(A.map(x=>String(x.S))).size,String(A[0].S/g)+"/"+String(min/g),prefix];
}
if(JSON.stringify(run(27,false))!=="[136,66,\"2640569625/490952704\",[[11,31],[11,47],[11,59],[31,43]]]")throw Error("length 27");
if(JSON.stringify(run(25,true))!=="[24,12,\"255816/70525\",[[11,13,19],[11,19,53],[13,29,89],[13,31,89]]]")throw Error("length 25");
```
