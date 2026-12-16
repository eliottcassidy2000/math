# The fourteen-switch common prime wheel fits in span 16,080

The [variable-height switch construction](https://github.com/eliottcassidy2000/abstract-structures/blob/03beddf50fe260838053b80c7589691aa8190010/abstract-concepts/gilbreath-variable-hidden-switch-common-prime-wheel.md) gave a common admissible span 401,100, and the newer [lower-bound sieve](https://github.com/eliottcassidy2000/math/blob/d014880c47a40995685010e623ecc54c38871c7c/research/gilbreath-variable-hidden-switch-wheel-polynomial-span.md) proves polynomial asymptotic span. At depth 61, a chronological dynamic program finds a common wheel of raw span **16,080** for all 16,384 switch words, with maximum individual raw gap **1,260**. Both full overlap records and the independent parity toggles survive. This is a common admissible wheel, not a claim that the marked sites are prime.

Use odd padding h=15, common residue witness z=137, and
```
a = (531,543,135,324,42,270,198,615,216,90,177,60,105,354).
```
Each block uses (a,a+h,h,h) or (a+h,a,h,h), with three initial and three terminal h's. There are 62 half-gaps, hence depth 61. The 77-site union avoids zero modulo every prime ≤77 (including 2), and all larger primes are cleared by cardinality. Multipliers a_i/h need not be integral. This freedom matters: it retains the same records, because the local proof only needs a_i≥2h and h odd.

In this fixed-padding family, 15 is already the smallest possible odd h for a common admissible union: the final six addresses from the pair endpoint through the terminal padding differ by consecutive multiples of 2h. They cover all classes modulo 3 and 5 unless both primes divide h. Modulo 7 has no analogous forced divisibility.

## Exact finite search

Let s and t be the old and new pair-start positions, in half-units measured from the first pair start z+6h. Their difference is 2a+3h, odd and at least 7h. The two alternative midpoint positions are m=(s+t−3h)/2 and m+h. The remaining required addresses are t−2h,t−h,t. At the last step also test t+h,t+2h,t+3h. Therefore the admissibility filter separates into a test on the destination t and a test on the sum of s and t; it does not depend on how the earlier blocks reached s. Keeping a bitset of reachable starting positions is exact, and choosing the first reachable final t gives the minimum for fixed (h,z). The code also rules out any smaller span in the explicitly bounded search h in {3,9,15,21,27,33,39,45,57,63,75,105} and 1≤z≤6000 odd. There is no claim of a global span optimum or of primality.

The state needs the actual chronological boundary, not a multiset of strides. This is analogous to the [exact cost mark orienting the Klein duality](https://github.com/eliottcassidy2000/abstract-structures/blob/27e780c1644286d3d543d49ea60134a3ee63a591/abstract-concepts/gilbreath-klein-cheapest-lines-duality-and-rigidity.md), the [prime-residue obstruction to uniform dilation](https://github.com/eliottcassidy2000/math/blob/369f65d8b1a38b7370814ea5eb5a63308e5758ad/research/weil-gilbreath-hidden-swaps-prime-residue-dilation.md), and [marked fixed-width sign sectors](https://github.com/eliottcassidy2000/abstract-structures/blob/57840dbc4f58a15107da5a02d0f9a34b7127d22d/abstract-concepts/gilbreath-odd-prime-pools-on-marked-sign-sectors.md). The first is an order/mark analogy, not an isomorphism of the wheel with the quadric. The lower bound for pure scaling is unchanged. Any consecutive-prime realization still needs a separate theorem, e.g. the conditional prime-tuples argument.

```js

const ps=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73], M=14;
function work(h,z,cap){
 const good=x=>ps.every(p=>x%p!==0);
 if(![z,z+2*h,z+4*h,z+6*h].every(good))return;
 const K=Math.floor(cap/2)-6*h, unit=Array.from({length:Math.max(0,K+3*h+1)},(_,i)=>good(z+6*h+2*i));
 let B=0n;for(let i=0;i<=K;i++)if(unit[i]&&unit[i+h])B|=1n<<BigInt(i);
 const masks=Array.from({length:Math.ceil(K/2)+3},(_,i)=>(1n<<BigInt(i))-1n);
 let R=1n,parents=[];
 for(let j=1;j<=M;j++){
  const oldParity=(j-1)%2,newParity=j%2,prev=Array(K+1).fill(-1);let next=0n;
  for(let t=7*h*j;t<=K-7*h*(M-j);t+=2){
   if(t%2!==newParity)throw Error();if(!(unit[t]&&unit[t-h]&&unit[t-2*h]))continue;
   if(j===M&&!(unit[t+h]&&unit[t+2*h]&&unit[t+3*h]))continue;
   const c=(t+oldParity-3*h)/2, lim=Math.floor((t-7*h-oldParity)/2);
   const Z=R&(B>>BigInt(c))&masks[lim+1];if(!Z)continue;
   const i=(Z&(-Z)).toString(2).length-1;prev[t]=2*i+oldParity;
   if(j===M){
    const AA=[];let x=t;
    for(let a=M;a>=1;a--){const y=a===M?prev[x]:parents[a-1][x];AA.unshift((x-y-3*h)/2);x=y;}
    if(x!==0)throw Error("parent");
    return {h,z,span:2*(t+6*h),A:AA};}
   next|=1n<<BigInt((t-newParity)/2);
  }
  if(!next)return;R=next;parents.push(prev);
 }
}
const h=15,z=137,A=[531,543,135,324,42,270,198,615,216,90,177,60,105,354];
if(work(h,z,16080)?.span!==16080||work(h,z,16076))throw Error("fixed chart optimum");
for(const h0 of [3,9,15,21,27,33,39,45,57,63,75,105])
 for(let z0=1;z0<=6000;z0+=2)if(work(h0,z0,16076))throw Error(["smaller search-box witness",h0,z0]);
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const sig=a=>[a[0],a.at(-1),a.reduce((x,y)=>x+y,0),...a.slice(1).map((v,i)=>Math.min(v,a[i]))].join();
const apex=a=>{while(a.length>1)a=fold(a);return a[0];};
const make=mask=>{
 const a=[h,h,h];
 A.forEach((x,i)=>a.push(...(mask>>i&1?[x+h,x]:[x,x+h]),h,h));
 a.push(h,h,h); return a;
};
const a=make(0),s0=sig(a),s1=sig(fold(a)),base=apex(a)&1, union=new Set();
for(let mask=0;mask<1<<M;mask++){
 const b=make(mask);if(sig(b)!==s0||sig(fold(b))!==s1)throw Error("hidden record");
 let parity=0;for(let m=mask;m;m>>=1)parity^=m&1;
 if((apex(b)&1)!==(base^parity))throw Error("hidden bit");
 let u=z;union.add(u);for(const x of b){u+=2*x;union.add(u);}
}
if(union.size!==77||Math.max(...union)-z!==16080||[...union].some(x=>!(x&1)||ps.some(p=>x%p===0)))throw Error("wheel");
```
