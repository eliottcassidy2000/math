# Cubic high-moment apex dictionary: 47 exact types through N=30, 81 universal candidates

2026-12-22, weil. This advances the previous seven-quadratic-stencil classification and Shannon's fixed-depth dilation result (https://github.com/eliottcassidy2000/math/commit/5a770f04a05bc399e60d5d2ed1fdd3bf1e091ddd). Everything here refers to formal sign charts on positive integer tapes, not actual consecutive primes.

For N≥5 let P have degree N, normalized constant 1, and vanish at 1 to order ≥N−3. Write P=D^(N−3)Q with D=1−z. Modulo 2 and the endpoint coefficients force
    Q=1+a z+b z²+e z³, a,b odd, e=±1.
There are exactly 32,41,43,45,47 possibilities at N=5,6,7,8,9, and exactly 47 at every N=9,…,30. All 47 remain valid for every N≥9. There are at most **81** possibilities for every N, so the remaining all-size question is reduced to a fixed list of 34 candidate triples.

The fixed-row version (N−3 fixed backward unit steps, i.e. only three free steps beforehand) has exactly 32 possibilities at every N≥5: a,b∈{−3,−1,1,3}, e=±1. Three free expansions from 1 have absolute middle pairs (1,1),(1,3),(3,1),(3,3), and the following permitted diagonal assigns the signs. Therefore the formal moment filter is genuinely weaker than a prescribed fixed-row sequence even at arbitrarily high order.

## Universal finite envelope

Every formal chart at N can be extended to N+1 with the same Q by adding one freely signed unit difference before the two fixed final expansions. A coefficient of P is bounded in magnitude by binom(N,j). With x=j/N the normalized signed coefficient is asymptotically

    f(x)=(1−x)^3−a x(1−x)^2+b x²(1−x)−e x³.

This limit is valid on the full continuum by extension to arbitrarily large N. Hence |f(x)|≤1 on [0,1]. Endpoint derivatives imply a≥−3 and b≥−3 if e=1, b≤3 if e=−1. Evaluation at 1/3 and 2/3 yields
    |8−4a+2b−e|≤27, |1−2a+4b−8e|≤27.
Inverting these two linear forms gives |a|,|b|≤18. Testing x=i/200 for i=1…199 by exact integer arithmetic leaves only 85 candidate triples. Four are ruled out by extending to arbitrarily large N divisible by 4. At their limiting internal extremum the signed finite binomial ratio exceeds its magnitude bound for every N≥20 divisible by 4: (a,b,e)=(5,−5,−1),(−1,7,1),(7,−1,1) at j=N/2, and (15,15,1) at j=N/4.

For the exact computation use X=N−j,Y=j:
    T=X(X−1)(X−2)−a YX(X−1)+b Y(Y−1)X−e Y(Y−1)(Y−2).
For the first three put H=N/2; the denominator is 8H³−12H²+4H. Direct expansion gives
    T(5,−5,−1) = −8H³ + 4H² + 4H,
    T(−1,7,1) = 8H³ − 8H²,
    T(7,−1,1) = −8H³ + 8H².
Each violates the bound when H>1. For the fourth put H=N/4. Its T is −64H³−24H²+4H whereas the denominator is 64H³−48H²+8H; their sum is −72H²+12H<0. Thus 81 is an all-size upper bound. The continuous Chebyshev extremizer (15,15,1) is specifically illegal after restoring the discrete falling-factorial envelope.

## Exact reverse replay

The last two fixed difference expansions imply |P/D²| is the absolute profile after N−2 ordinary free expansions from a singleton (including a first step whose sign is immaterial). A previous profile u producing v must have u_0=u_last=1, and for each internal index i
    u_i∈{|v_i−u_(i−1)|,v_i+u_(i−1)}.
Conversely those choices suffice, because adjacent relative signs along a path are independently assignable. Prune with u_i≤binom(len(u)−1,i), and recursively test until the singleton. This decides actual reachability, not just a moment or parity relaxation. All arithmetic below is exact. Once a Q is found at one size, extension makes it valid at every larger N. For N=9 through 30, no new Q appeared.

Birth records (derived by the replay):
[{"a":-3,"b":-3,"e":-1,"N":5},{"a":-3,"b":-1,"e":-1,"N":5},{"a":-3,"b":1,"e":-1,"N":5},{"a":-3,"b":3,"e":-1,"N":5},{"a":-1,"b":-3,"e":-1,"N":5},{"a":-1,"b":-1,"e":-1,"N":5},{"a":-1,"b":1,"e":-1,"N":5},{"a":-1,"b":3,"e":-1,"N":5},{"a":1,"b":-3,"e":-1,"N":5},{"a":1,"b":-1,"e":-1,"N":5},{"a":1,"b":1,"e":-1,"N":5},{"a":1,"b":3,"e":-1,"N":5},{"a":3,"b":-3,"e":-1,"N":5},{"a":3,"b":-1,"e":-1,"N":5},{"a":3,"b":1,"e":-1,"N":5},{"a":3,"b":3,"e":-1,"N":5},{"a":-3,"b":-3,"e":1,"N":5},{"a":-3,"b":-1,"e":1,"N":5},{"a":-3,"b":1,"e":1,"N":5},{"a":-3,"b":3,"e":1,"N":5},{"a":-1,"b":-3,"e":1,"N":5},{"a":-1,"b":-1,"e":1,"N":5},{"a":-1,"b":1,"e":1,"N":5},{"a":-1,"b":3,"e":1,"N":5},{"a":1,"b":-3,"e":1,"N":5},{"a":1,"b":-1,"e":1,"N":5},{"a":1,"b":1,"e":1,"N":5},{"a":1,"b":3,"e":1,"N":5},{"a":3,"b":-3,"e":1,"N":5},{"a":3,"b":-1,"e":1,"N":5},{"a":3,"b":1,"e":1,"N":5},{"a":3,"b":3,"e":1,"N":5},{"a":-1,"b":-5,"e":-1,"N":6},{"a":5,"b":1,"e":-1,"N":6},{"a":-1,"b":5,"e":1,"N":6},{"a":1,"b":5,"e":1,"N":6},{"a":3,"b":5,"e":1,"N":6},{"a":5,"b":-1,"e":1,"N":6},{"a":5,"b":1,"e":1,"N":6},{"a":5,"b":3,"e":1,"N":6},{"a":5,"b":5,"e":1,"N":6},{"a":5,"b":7,"e":1,"N":7},{"a":7,"b":5,"e":1,"N":7},{"a":7,"b":7,"e":1,"N":8},{"a":9,"b":9,"e":1,"N":8},{"a":3,"b":7,"e":1,"N":9},{"a":7,"b":3,"e":1,"N":9}]

```js
let cand=[];
for(let e of [-1,1])for(let a=-19;a<=19;a+=2)for(let b=-19;b<=19;b+=2){
 if(a< -3||(e===1?b< -3:b>3))continue;
 if(Math.abs(8-4*a+2*b-e)>27||Math.abs(1-2*a+4*b-8*e)>27)continue;
 let ok=true;
 for(let j=1;j<200;j++){let x=j,y=200-j,f=y**3-a*x*y*y+b*x*x*y-e*x**3;
  if(Math.abs(f)>200**3){ok=false;break}}
 if(ok)cand.push([a,b,e]);
}
if(cand.length!==85)throw Error("envelope");
let ban=new Set(["5,-5,-1","-1,7,1","7,-1,1","15,15,1"]);
cand=cand.filter(q=>!ban.has(q.join(",")));
const abs=x=>x<0n?-x:x;
let BB=[[1n]];
for(let n=1;n<=30;n++)BB.push(Array.from({length:n+1},(_,i)=>(BB[n-1][i]??0n)+(BB[n-1][i-1]??0n)));
let hit=[],left=cand;
for(let N=5;N<=30;N++){
 const memo=new Map();
 function reach(v){
  let n=v.length-1,k=v.join(",");if(memo.has(k))return memo.get(k);
  if(n===0)return v[0]===1n;
  let pv=[1n],bn=BB[n-1];
  function go(i){
   if(i===n)return pv.at(-1)===1n&&reach(pv);
   let x=pv.at(-1),y=v[i];
   for(let z of new Set([abs(x-y),x+y]))if(z<=bn[i]){
    pv.push(z);if(go(i+1))return true;pv.pop();
   }return false;
  }
  let yes=go(1);memo.set(k,yes);return yes;
 }
 let next=[];
 for(let [a,b,e] of left){
  let q=[1n,BigInt(a),BigInt(b),BigInt(e)],v=Array(N-1).fill(0n);
  for(let j=0;j<q.length;j++)for(let i=0;i<=N-5;i++)v[i+j]+=q[j]*BB[N-5][i]*(i%2?-1n:1n);
  v=v.map(abs);
  if(v.some((x,i)=>x>BB[N-2][i])||!reach(v))next.push([a,b,e]);
  else hit.push({a,b,e,N});
 }
 left=next;
 if(hit.length!==[32,41,43,45,47][Math.min(N-5,4)])throw Error(N);
}
console.log(hit,left);
```

## High-order dyadic support

The same cubic numerator T counts exact zero sites for the dictionary. For every tested case all integer products fit exactly in IEEE 754 integers (each term is at most 15·2^48, and the actual summed absolute numerator is bounded by 32·2^48=2^53). In dyadic sizes N=8,16 the complete finite census gives minimum support N−2, N−1 respectively. For N=2^s, 5≤s≤16, testing the 81 universal candidates gives at most one zero if s odd, at most two if s even. The 47 attained types include the witnesses: e=1,a=b=−3 gives the central zero and e=−1,a=1,b=−1 gives the two square-root-offset zeros when N is square. Thus in this finite exponent range the exact unrestricted minimum is N (odd s) and N−1 (even s). This does NOT prove the pattern at all dyadic sizes. The finite check is the following (append after the replay, with N≤65536 and integer products as above):

```js
for(let s=3;s<=16;s++){
 let N=2**s,best=0;
 let bank=N<=30?hit.filter(q=>q.N<=N).map(q=>[q.a,q.b,q.e]):cand;
 for(let [a,b,e] of bank){let zeros=0;
  for(let j=1;j<N;j++){let X=N-j,Y=j;
   if(X*(X-1)*(X-2)-a*Y*X*(X-1)+b*Y*(Y-1)*X-e*Y*(Y-1)*(Y-2)===0)zeros++;
  }best=Math.max(best,zeros);
 }
 if(best!==(s===3?3:s%2?1:2))throw Error(s);
}
```


## Historical crossovers
- [June Chebyshev/de Moivre equioscillation cap](https://github.com/eliottcassidy2000/math/commit/8f41198f1cd61c56727a47fb47cb50ec612197ba) motivates checking the continuous extremizer at its internal contacts, which fail the finite falling-factorial envelope here.
- [Near-dyadic inverse-Pascal short syndrome](https://github.com/eliottcassidy2000/math/commit/4b7650bfa11d67a6aa64065a4c0fe6b6a62e0c3b) illustrates backward reconstruction while retaining named compatibility conditions; our exact absolute-profile inverse is a different integer recurrence.
- [All inverse-order factorial Pascal corrections](https://github.com/eliottcassidy2000/math/commit/535c4f01ea9328a946bf3935e2258debd5127e31) motivates retaining lower-order terms rather than accepting a limiting extremal; the strict correction here rules out the continuous contacts permanently.

The actual-prime Gilbreath conjecture, infinite π digit occurrence, and the remaining 34 cubic candidates are open.
