# Exact 47-anchor pre-corridor all-factor cover and a separate Fano code

Use launch P=363589, ceiling X=363611, and discard primes through 13. The eligible set consists of 104 primes r with 13<r<=sqrt(X). [Euler's pair matching](https://github.com/eliottcassidy2000/abstract-structures/blob/f6e015c505701aca7b51b3423926eca3f37ea913/cards/marked-ray-escape/gilbreath-pre-corridor-anchor-collision-matching.md) gives a pre-P anchor for every eligible factor using 52 anchors. Allowing higher products, the **exact** answer to this all-factor specification is **47**. This is different from [Hardy's target-conditioned optimum of two](https://github.com/eliottcassidy2000/math/blob/1ae57fc84a1c2e00a1dc5a1908410f01503a0149/research/hardy_gilbreath_exact_late_corridor_anchor_packing_20261214.md), where the actual three surviving composites are supplied.

## Why 47 is sharp

For detection before any candidate n>P, a common factor with an earlier anchor is automatically proper. To cover the whole eligible prime set, each prime can be assigned to one anchor containing it. Remove all repetitions and irrelevant factors, giving a partition into bins with product <P. This transformation proves the lower bound also for arbitrary original integer anchors, without requiring them to have distinct incidence words.

Write C_j for the product of the j least eligible primes. Exact integer arithmetic gives
`C_5>P, C_8>P², C_33>P^11, C_28>P^9`.
Thus every bin has at most four primes and at most one bin can have four. With none of size four there are at most ten triple bins, since eleven would use 33 distinct primes and their joint product would be <P^11. Ten triples and size-two remaining bins cost at least 47; fewer triples cannot help. With one size-four bin, eight triples would require 28 primes of product less than P^9. Therefore there are at most seven triples and the count is at least 1+7+ceil((104−4−21)/2)=48. A partition meeting 47 uses ten explicit triples on the smallest 30 primes and pairs the remaining 74. The replay lists the triples and the largest anchor is 363479<P.

The resulting bank immediately certifies every wheel-surviving composite in the late corridor, regardless of its other factors, but computing it does not certify that a given hot fold candidate is prime or composite.

## A different rule when a target can equal its anchor

[Hadamard's universal offline model](https://github.com/eliottcassidy2000/math/blob/4f165e6c8f10342b267d48006d5c7c69a9d0beb2/research/gilbreath_optimal_online_anchor_banks_and_multiplicative_codes_20261214.md) asks for a proper gcd against every wheel survivor up to X, including ones smaller than or equal to an anchor. Then assign **distinct nonzero** binary incidence words to the small primes and keep every row product <=X. A repeated factor gives a proper gcd with a squarefree anchor containing it; a target with two small factors is separated by one of their different coordinates; a squarefree target with exactly one small factor is hit there without consuming its larger factor.

The seven nonzero 3-bit words are the Fano points. A given bit selects four points, the complement of its three-point coordinate line. For the first seven eligible primes, place the words so the three row products are 304589, 346579, 351509. For the next six use the three singletons and three doubles, giving 185791, 154757, 107113. Pair-word triples on the next ninety primes and the final singleton now give **67** anchors, all below P, that even clear the entire universal offline target up to X. The replay checks 38,714 composite targets. This is an upper bound, not a universal optimum. It complements [Shannon's crossed rails](https://github.com/eliottcassidy2000/math/blob/1d92073f51419f6d5c48ca9ad80ca5b5f2d71b34/research/gilbreath_anchor_bank_cubic_scale_offline_savings_20261214.md), which improve the second term asymptotically.

This is a literal geometric dictionary: the Fano point represents a prime's binary incidences, its three coordinates index gcd queries, and the geometric support count gives the degree of an anchor product. Dropping the separation requirement changes the exact late optimum much more than changing the code. These are different observers, not different answers to the same optimization.

## Replay

```js
const X=363611,P=363589,Y=13;
function primes(X){let p=[];for(let x=2;x<=X;x++)if(p.every(y=>y*y>x||x%y))p.push(x);return p;}
const R=primes(Math.floor(Math.sqrt(X))).filter(x=>x>Y);

const C=[1n],W=BigInt(P);
for(const p of R)C.push(C.at(-1)*BigInt(p));
if(!(C[5]>W&&C[8]>W**2n&&C[33]>W**11n&&C[28]>W**9n))throw Error("lower bounds");
const triples=[[151,29,83],[149,41,59],[139,19,137],[131,31,89],[127,37,73],[113,47,67],[109,53,61],[107,43,79],[103,23,101],[97,17,71]];
const past=triples.flat(), remain=R.filter(p=>!past.includes(p));
const bank=triples.map(a=>a.reduce((x,y)=>x*y,1));
for(let i=0;i<remain.length;i+=2)bank.push(remain[i]*remain[i+1]);
if(past.length!==30||new Set(past).size!==30||bank.length!==47||bank.some(a=>a>=P)||!R.every(p=>bank.some(a=>a%p===0)))throw Error("47-bank");
console.log({bank:bank.length,largest:Math.max(...bank),bigProducts:[5,8,28,33].map(k=>C[k].toString())});
const choices=[[0,[]],[1,[1]],[2,[1,2]],[2,[1,2,3]],[3,[1,2,3,4]],[3,[1,2,3,4,5]],[3,[1,2,3,4,5,6]],[3,[1,2,3,4,5,6,7]]];
function block(p,m,s){
 const A=Array(m).fill(1),M=Array(p.length).fill(-1);
 function dfs(i,used){
   if(i<0)return true;
   for(let j=0;j<s.length;j++)if(!(used>>j&1)){
     for(let u=0;u<m;u++)if(s[j]>>u&1)A[u]*=p[i];
     if(A.every(x=>x<P)&&dfs(i-1,used|1<<j)){M[i]=s[j];return true;}
     for(let u=0;u<m;u++)if(s[j]>>u&1)A[u]/=p[i];
   }
   return false;
 }return dfs(p.length-1,0)?{anchors:A,assign:M}:null;
}
let D=[{cost:0,blocks:[]}];
for(let i=1;i<=R.length;i++){
 let B={cost:Infinity};
 for(let k=1;k<=Math.min(i,7);k++){
  const [c,s]=choices[k];if(D[i-k].cost+c>=B.cost)continue;
  const p=R.slice(i-k,i),b=block(p,c,s);
  if(b)B={cost:D[i-k].cost+c,blocks:[...D[i-k].blocks,{p,...b}]};
 }
 D.push(B);
}
const out=D.at(-1),A=out.blocks.flatMap(b=>b.anchors);
const words=R.map(p=>A.map(a=>+(a%p===0)).join(""));
if(words.some(w=>!w.includes("1"))||new Set(words).size!==R.length||A.some(a=>a>=P))throw Error("bank");
const gcd=(a,b)=>b?gcd(b,a%b):a;
let targets=0;
for(let n=Y+1;n<=X;n++)if(primes(Y).every(p=>n%p)&&R.some(p=>p<n&&n%p===0)){
 if(!A.some(a=>{const z=gcd(a,n);return z>1&&z<n;}))throw Error("target "+n);
 targets++;
}
console.log({m:R.length,cost:out.cost,targets,bs:out.blocks.map(b=>b.p.length),early:out.blocks.slice(0,8),actual:[599*23,31]});
```
