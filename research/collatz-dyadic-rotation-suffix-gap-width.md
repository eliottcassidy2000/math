# The minimum dyadic band forces a rotation law on ordered-gap suffixes
     
**Result on the [Banthia cycle inputs and 447-period CSV](https://github.com/anotb/collatz-density/tree/main/cycles):** any cycle at a listed period has at least **44,677,182,487,845** distinct odd sites at or above twice its minimum. Separately, without the period-list assumption, a positive cycle with 10^5≤k≤10^20 odd sites must have **more than k/129** such sites. Neither conclusion eliminates a listed period.
     
This builds on [Kaczynski's ordered gap chains and shared width](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md), [Hadamard's marked primitive gap vectors](https://github.com/eliottcassidy2000/math/blob/89bb1b598e59e5371f20614fb6ab222f2e5ee012/research/collatz-marked-gap-chain-exact-primitive-width.md), and [Erdős's all-period height envelope](https://github.com/eliottcassidy2000/math/blob/054d8af3ba53b4a90cfcb8c73ffbdadc8ee27390/research/collatz-dyadic-shared-width-uniform-one-in-137.md). The extra constraint is that an actual lower endpoint **cannot grow by a factor of two across any suffix** within the band.
     
## An exact per-chain width
     
Write β=log₂3. Consider a chain of L+1 gaps within [m,2m). Fix its lower endpoint trajectory x_0,…,x_L, and let H_j count its halvings through move j. For any suffix of length q=L−j, the affine recursion gives
     
    2m > x_L > 3^q x_j / 2^(H_L−H_j) ≥ 3^q m / 2^(H_L−H_j)
     
for q>0; q=0 is trivial. Consequently H_L−H_j≥floor(qβ), including when qβ lies arbitrarily close to an integer (for q>0 it is irrational). Both endpoints have the same marked steps, so their difference is propagated without the +1 term. Integrality and even terminal gap imply that the terminal gap is at least 2·3^L (3 and 2 are coprime), and the jth gap is at least 2·3^j·2^floor((L−j)β). Sum to get the exact local bound W_ℓ for ℓ=L+1:
     
    W_0=0,   W_(ℓ+1)=3 W_ℓ + 2^(1+floor(ℓβ)).
     
The first values are 0,2,10,46,170,638,2170,7534. In exact code floor(ℓβ) is the binary length of 3^ℓ minus one. No approximate floor is needed. The recurrence gives strictly increasing first differences, hence discrete convexity.
     
**Sharp for two named trajectories in a band, not claimed sharp for adjacent gaps in a cycle.** For fixed L let their ideal terminal log phase θ satisfy max_{0≤q≤L} {qβ}<θ<1. The ideal earlier phases are θ−{qβ}, all strictly inside (0,1). Use the word whose suffix halving totals are floor(qβ); the differences of those numbers are 1 or 2. A fixed finite halving word specifies a single initial odd cylinder modulo 2^(H_L+1): inductively the first step sends its own cylinder, via a step of size 6 in the image, onto every required odd residue of the remaining 2-power precision. Pick x_0 in this cylinder within O(2^(H_L+1)) of the ideal x_0 for arbitrarily large odd m. Pick the second endpoint x_0+2^(H_L+1), in the same cylinder. Each realized coordinate differs from its prescribed interior ideal by O_L(1), because fixed finite affine drift and the cylinder displacement are bounded independently of m. Both stay in the band for large m, and exact gap propagation gives every specified width at equality. The simultaneous floor law is therefore not just an independent lower bound at each position.
     
## Shared width and reciprocal budget
     
For a hypothetical positive cycle write s for the population at or above 2m, n=k−s−1 for the number of in-band gaps, and p=min(n,3s+1) for the maximum number of chains if n>0. Splitting lowers width, and discrete convexity balances the optimal chain lengths. For n=pq+r the all-chain cost
     
    C(s)=(p−r)W_q + r W_(q+1)
     
is strictly below m. Also, for Δ=h log 2−k log 3, the cycle product and log(1+x)<x give
     
    Δ < (k−s)/(3m) + s/(6m) = (2k−s)/(6m).
     
So 6Δ C(s)<2k−s. The feasible condition is monotone: at fixed p, deleting one gap from a longest arm drops cost by at least C/n by convexity, and granting more arms only lowers it. The right hand side drops by relative fraction 1/(2k−s), smaller than 1/n. This justifies bisection, not an assumption of survival monotonicity.
     
The four least ordinary periods have new quotas 44,677,182,487,845, 49,227,608,843,776, 53,733,989,132,415, 57,374,418,828,009. The minimum over all 447 belongs to the first period. The cutoff at length 200 in the integer replay is licensed by a direct check that one such chain already exceeds the period's upper bound on m.
     
**Uniform bound.** Import the existing exact m<10^20 k certificate for k≤10^20, including the rational-equality case. With D=W_43−W_42 and I=W_42−42D<0, convexity gives C≥Dn+Ip. If s≤k/129 and k≥K=10^5, then
     
    C/k ≥ ((129K−K−129)D+(3K+129)I)/(129K)
        > 10^20.
     
The last inequality is integer arithmetic in the replay. This contradicts the height bound without using the completeness of the period list.
     
Cross-archive transfers: [Wythoff's floor-and-address reconstruction](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4) suggests marking a whole rotation word, not just its length; [native wedge shared-rank controls](https://github.com/eliottcassidy2000/math/commit/c49370cdbf6c331a735a17c690a8e865beb3ac2b) keep the named source instead of using matching moment totals; [the regular-return Gram audit](https://github.com/eliottcassidy2000/math/commit/63fa5b5c0f4ede94748271533165ec320b4e18de) keeps integral marked comparisons distinct from their scalar quotient. Here the sharp arithmetic relaxation is a single mechanical halving word realizing all the lower suffix bounds at once.
     
## Replay (Node.js)
     
Save the following as a script and pass [the public CSV](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv) as its first argument:
     
```js
function replay(csv){
 const M=10n**65n;
 function logI(d) {
   let lo=0n; for(let j=0n;j<70n;j++)lo+=2n*M/((2n*j+1n)*d**(2n*j+1n));
   const den=141n*d**139n*(d*d-1n);
   return [lo,lo+70n+(2n*M+den-1n)/den];
 }
 const [lo2]=logI(3n),[,hi3]=logI(2n), W=[0n];
 for(let j=0;j<=201;j++) W.push(3n*W.at(-1)+(1n<<BigInt((3n**BigInt(j)).toString(2).length)));
 const out=[];
 for(const row of csv.trim().split(/\r?\n/).slice(1)){
   const [N,k,h]=row.split(",").slice(0,3).map(BigInt),D=h*lo2-k*hi3;
   if(D<=0n||3n*D*W[200]<=k*M)throw Error("raise precision or cap");
   const ok=s=>{
     const n=k-s-1n; if(!n)return true;
     const p=n<3n*s+1n?n:3n*s+1n,q=n/p,r=n%p;
     if(q>=200n)return false;
     const L=(p-r)*W[Number(q)]+r*W[Number(q)+1];
     return 6n*D*L<(2n*k-s)*M;
   };
   let lo=0n,hi=k-1n;
   while(lo<hi){const j=(lo+hi)>>1n;if(ok(j))hi=j;else lo=j+1n;}
   out.push([N,lo]);
 }
 return {N:out.length, best:out.reduce((a,b)=>a[1]<b[1]?a:b), head:out.slice(0,4), W:W.slice(0,8)};
}
const fs=require("node:fs"), assert=require("node:assert/strict"), v=replay(fs.readFileSync(process.argv[2],"utf8"));
assert.equal(v.N,447);assert.deepEqual(v.best,[11115567857750527n,44677182487845n]);
let W=[0n];for(let l=0;l<=42;l++)W.push(3n*W.at(-1)+(1n<<BigInt((3n**BigInt(l)).toString(2).length)));
const D=W[43]-W[42],I=W[42]-42n*D,K=100000n;
assert((129n*K-K-129n)*D+(3n*K+129n)*I>10n**20n*129n*K);
console.log(v.head);
```
