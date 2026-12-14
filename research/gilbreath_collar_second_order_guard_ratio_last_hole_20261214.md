# The cap-ten collar changes which hole survives and how the guard ratio converges

The [guard phase comparison](https://github.com/eliottcassidy2000/math/commit/5d48b6d55ba3bfbf51f8e3c6fbc61921004f2a77) gives a limiting failure ratio around 0.794 for the full collar versus the core. The [marked union wheel ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/69e13768e5666fa6fe2899ff9134a815e21b1f75) distinguishes the actual missing sites from their count. Keeping pairs of holes gives two more exact statements:
1. The failure ratio is **strictly above its limit** for all sufficiently large wheels (not a monotonicity claim).
2. Given failure, the probability of **at least two** missing guards is asymptotically 0.765–0.767 times as large for the collar as for the core. And the most likely single missing guard changes from offset 44 to offset 20.

These are conditional CRT-chart probabilities. They do not estimate the frequency of actual prime blocks.

## Universal tail by subset size

Let H be either selected site set with size k (32 or 50), and M_{j,H}(Q) be the sum over j-element subsets of the eight named holes of the probability they all remain unguarded through Q. Thus M₁ is the mean number of holes and M₂ is the second binomial moment. All selected offsets and named holes are mutually distinct modulo each prime above 318. For every j the later factor is
```
P_(j,k)(Q) = ∏_(318<p≤Q) (1−j/(p−k)).
```
With w=P_(1,32)(Q), each ratio P_(j,k)/w^j converges to a positive constant with relative error O(1/Q): the factors are 1+O(1/p²), and the all-integer reciprocal-square tail is O(1/Q). [Mertens' prime product law](https://math.colgate.edu/~integers/graham17/graham17.pdf#page=1) gives w comparable to 1/log Q. Consequently, for positive constants A_H,B_H,
```
M_(1,H)=A_H w(1+O(1/Q)),    M_(2,H)=B_H w²(1+O(1/Q)),
Pr_H(failure)= A_H w − B_H w² + O(w³).
```
Pair overlaps are real, not an independent-hole approximation. The same calculation gives a polynomial in w through degree eight with an additive O(w/Q) error.

## Exact sign and second-order ratio

Write R=A_collar/A_core and β_H=B_H/A_H. In the notation of the prior proof, R lies between 0.793 and 0.795. Dividing the two failure expansions gives
```
Pr_collar(failure)/Pr_core(failure)
= R [1+(β_core−β_collar) w+O(w²)].
```
The limiting β ratio is computed from M₂/M₁ at Q₀=10007, whose exact collar/core ratio is between 0.7669030 and 0.7669031, multiplied by
```
∏_(p>Q₀) (1−18/((p−51)(p−34))).
```
The product is at least 1−18/9957 by telescoping over all integers from 10008. Thus 0.765<β_collar/β_core<0.767. In particular the first correction has a strictly positive sign. Also Pr(at least two unguarded | failure)=β_H w+O(w²), giving the second claimed comparison.

For the identity of the last unguarded hole, any singleton weight divided by the sum of singleton weights is **exactly fixed once Q≥318**. The probability that two holes survive given failure vanishes. Thus these rational weights are the limiting distribution of the last hole. The core's largest weight is offset 44 (18.188…%); the collar's is offset 20 (23.837…%). Offset 170 shifts from 13.082…% to 5.556…%. This distinction would be lost by recording only the number of unguarded holes.

## Exact replay

The numerators below count CRT residue choices. Common denominators cancel in the single/pair ratio and in within-board hole proportions. Comparisons use only integer arithmetic.
```js
const got=(()=>{
const C=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216];
const S=[2,20,44,84,116,170,176,186];
const F=[-34,-28,-24,-18,-10,-6,...C,224,234,240,242,246,252,254,260,266,270,276,284];
const mod=(x,p)=>(x%p+p)%p;
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
const ps=Array.from({length:10006},(_,i)=>i+2).filter(prime);
function sums(H){
 const masks=[];for(let x=1;x<256;x++){const t=S.filter((_,i)=>x>>i&1);if(t.length<=2)masks.push([t,1n]);}
 let D=1n;
 for(const p of ps){
  const R=new Set(H.map(z=>mod(z,p))),m=p-R.size;D*=BigInt(m);
  for(const pair of masks){const B=new Set(pair[0].map(z=>mod(z,p)).filter(z=>!R.has(z)));pair[1]*=BigInt(m-B.size);}
 }
 const A=[0n,0n,0n];for(const [t,n] of masks)A[t.length]+=n;return [D,A[1],A[2]];
}
const [DC,UC,BC]=sums(C),[DF,UF,BF]=sums(F);
return [String(10000000n*BF*UC/(BC*UF)),String(10000000n*UF*DC/(UC*DF)),C.length,F.length];

})();
if(got.join()!=="7669030,7946626,32,50")throw Error("pair ratio");
const weights=(()=>{
const C=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216];
const S=[2,20,44,84,116,170,176,186];
const F=[-34,-28,-24,-18,-10,-6,...C,224,234,240,242,246,252,254,260,266,270,276,284];
const mod=(x,p)=>(x%p+p)%p;
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
const ps=Array.from({length:10006},(_,i)=>i+2).filter(prime);

function weights(H){
 let z=S.map(()=>1n);
 for(const p of ps){
  const R=new Set(H.map(x=>mod(x,p))),m=p-R.size;
  for(let j=0;j<S.length;j++)z[j]*=BigInt(m-(!R.has(mod(S[j],p))?1:0));
 }
 const T=z.reduce((a,b)=>a+b,0n);
 return z.map(x=>100000n*x/T).map(Number);
}
return [weights(C),weights(F)];
})();
if(JSON.stringify(weights)!=="[[8334,16094,18188,8282,17435,13082,10185,8397],[7800,23837,19302,6881,19447,5556,10768,6404]]")throw Error("hole weights");
```
