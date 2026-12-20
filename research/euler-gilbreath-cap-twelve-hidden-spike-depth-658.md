# A three-way hidden spike reaches the full cap-twelve fence at depth 658

Combine [the exact 164-gap cap-twelve fence](https://github.com/eliottcassidy2000/math/blob/1e04ee018f772adc5122b5f668ee1653632d70a7/research/euler-gilbreath-cap-twelve-exact-164-wheel-fence.md) with [the hidden-source test at cap ten](https://github.com/eliottcassidy2000/math/blob/cd99276cb2b9d869407232088f2a0b189f8e6f1a/research/hadamard-gilbreath-sharp-hidden-two-and-three-spike-depths.md). At cap twelve (half-gap cap 6), the full depth ceiling with three joins is 658. There is a *genuinely three-way* hidden arrangement at that very ceiling: spike offsets 164,329,494 and directions (1,12,12). Every proper subset has apex slope zero in this fixed direction, but the full slope is 2. The exact full apex is 2H−1701943509084 for H≥2593335335545 with the following arm word. This is sharp for the three-source length question. For two sources, one hidden witness is at depth 483 with arm lengths (157,161,164), spike offsets (157,319) and weights (23,19); its two singleton slopes vanish while its full apex is 2H−3708730 for H≥6562871. No two-source optimality claim is made.

Use W below, one of the verified extremal cap-twelve arms. To make either splice all-wheel admissible, choose H large and a multiple of the product of odd primes through the number of marked sites. Use successive starting positions whose spacings are w_i H, so the gap between arms is w_i H minus the sum of the previous arm. At each tested prime the whole word then reads a subset of the same normalized W offsets, and larger primes cannot exhaust the number of sites. At prime 2 the ordinary offsets all have the required even parity. When testing proper subsets of growing spikes, hold the removed spacings at any fixed sufficiently large multiple of the same product: this preserves admissibility and changes only constants, not slopes.

Exact affine replay:
```js
const W=[..."21234351231623313665121563642135631243654623421215612613534335343545315451632316512165154362361212432634321542135615342123343356312453124635135151515363346323421212"].map(Number);
function go(sizes,weights){
 let a=sizes.flatMap((n,i)=>{const g=W.slice(0,n);return [
   ...g.map(v=>[0,BigInt(v)]),
   ...(i<weights.length?[[weights[i],-BigInt(g.reduce((a,b)=>a+b,0))]]:[])
 ];}),H=0n;
 while(a.length>1)a=a.slice(1).map(([s,b],i)=>{
  const[t,c]=a[i],u=s-t,v=b-c;
  if(u){const h=(v<0n?-v:v)/BigInt(Math.abs(u));if(h>H)H=h;}
  return u<0||u===0&&v<0n?[-u,-v]:[u,v];
 });
 return [a[0][0],String(a[0][1]),String(H+1n)];
}
const A=[164,164,164,164],D=[1,12,12];
for(let j=0;j<7;j++)if(go(A,D.map((x,i)=>j>>i&1?x:0))[0])throw Error(j);
if(go(A,D).join()!=="2,-1701943509084,2593335335545")throw Error("triple");
const B=[157,161,164];
if(go(B,[23,0])[0]||go(B,[0,19])[0]||go(B,[23,19]).join()!=="2,-3708730,6562871")throw Error("pair");
const S=[0];for(const x of W)S.push(S.at(-1)+x);
for(let p=3;p<=165;p+=2){
 let is=true;for(let q=2;q*q<=p;q++)if(p%q===0){is=false;break;}
 if(is&&new Set(S.map(x=>x%p)).size===p)throw Error(p);
}
```

The repeated phase is essential: individually invisible directions do not add linearly after intermediate absolute differences. These finite words are not observed consecutive-prime gaps and do not threaten the anchored prime-2 wall unless an actual adjacency and transport argument is supplied.
