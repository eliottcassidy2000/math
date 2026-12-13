# A203069: prime-count displacement and a five-comparison tracker

[A203069](https://oeis.org/A203069) starts with 1 and greedily chooses the smallest unused positive integer whose sum with the previous term is odd composite. The sharp displacement eight and jump eleven are the bounds supplied in the research thread; the all-time finite-state claim below is conditional on those two bounds, not an independent proof of them. The weaker displacement and surjectivity below are unconditional.

## Analytic permutation proof with a quantitative bound

Parity alternates with the position. Before n exactly k=floor((n−1)/2) previously used numbers have the requested parity. Among candidates of that parity take the progression y+a(n−1)≡0 mod 3. Its step is six; among its first k+2 terms at most k were used and at most one gives sum 3. Thus a(n)≤3n+9 for all n≥2, and the sequence is defined indefinitely.

Write π(t) for the prime-counting function. At a choice m=a(n) every unused smaller candidate of the same parity must sum with the previous term to a prime. The count of smaller candidates of that parity, minus k, is (m−n)/2. It is at most the number of such rejected prime sums, because some previous terms of that parity may themselves be larger than m. The coarse bound on the two summands gives
```
a(n)−n ≤ 2π(6n+15).
```
For the opposite bound, fix a currently missing m≤n with m≡n mod 2, and consider the k earlier positions of that parity. At most one lacks a predecessor. The other predecessors are distinct, and at most π(4n+9) of their sums with m are prime. Every other such position had m available and composite-admissible, and therefore used a distinct smaller number. There are only floor((m−1)/2) such smaller numbers of the right parity. Hence
```
n−m ≤ 2π(4n+9)+2.
```
Taking m=a(n) proves the lower displacement bound. Taking fixed m and n→∞ along its parity proves that m cannot stay missing: π(X)=o(X). Since no number repeats by construction, this proves surjectivity and uniqueness. The elementary Chebyshev prime bound makes the displacement O(n/log n) without relying on the reported sharp certificate. This proof is a counting control, not a new claim of priority for the permutation theorem.

## Exact window implied by the sharp bounds

Assume the reported |a(n)−n|≤8 and |a(n)−a(n−1)|≤11. Before position n≥9 all labels ≤n−9 have appeared, and every label ≥n+8 is unused. Among the sixteen positions n−8,…,n+7 exactly eight are used, **four of each parity**. Indeed the used count of each parity equals the count in positions 1,…,n−1; subtract the fixed initial segment 1,…,n−9. There are exactly **five unused labels of target parity** in n−8,…,n+8, so one step requires at most five arithmetic comparisons rather than testing every address in the displacement window. Throw away labels more than eleven from the predecessor. The predecessor is one of the four occupied opposite-parity sites, or n−9. Thus there are at most binom(8,4)^2·5=24,500 labeled offset states, before excluding any unrealizable ones. The tested sums are among the seventeen odd values from 2n−17 through 2n+15. Choose the least legal candidate, then shift the window by one. This finite tracker still receives changing primality bits; it neither proves the sharp bounds nor implies periodicity of the actual permutation.

The finite-address analogy with the 64-row seam is exact only at the level of method. Both admit a parity-constrained record much smaller than the unconstrained data. In A203069 the arithmetic input is prime rejection and the count by parity allows five tests; in the seam the two half-counts lift to an affine divisible code, and the constraint is on geometric variance. The numbers 8 or 11 do not enter the seam proof.

## Replay

Independent greedy sieve through position 200,000; this checks 199,992 full windows and sees both signs of displacement eight and jump eleven (the latter first occurs from 2 to 13). A finite replay is not a uniform certificate.
```js
const run=(N)=>{
 const P=new Uint8Array(6*N+32).fill(1);P[0]=P[1]=0;for(let p=2;p*p<P.length;p++)if(P[p])for(let j=p*p;j<P.length;j+=p)P[j]=0;
 const used=new Uint8Array(3*N+32), next=[2,1]; let prev=1, min=0,max=0,jump=0,ex={},rows=0;
 used[1]=1;
 for(let n=2;n<=N;n++){
  const k=n&1;while(used[next[k]])next[k]+=2;let m=next[k];
  while(used[m]||P[prev+m])m+=2;
  const delta=m-n,dr=Math.abs(m-prev);
  if(delta<min){min=delta;ex.min=[n,m]}if(delta>max){max=delta;ex.max=[n,m]}if(dr>jump){jump=dr;ex.jump=[n,prev,m]};
  if(n>=9){
   if((n%2?next[0]:next[1])<1)throw Error();
   let ct=[0,0],good=[];
   for(let j=n-8;j<=n+8;j++){if(used[j])ct[(j-n)&1]++;else if((j&1)==k)good.push(j);}
   if(ct[0]!==4||ct[1]!==4||good.length!==5||good.find(j=>!P[prev+j]&&Math.abs(prev-j)<=11)!==m)throw Error("window at "+n);
   rows++;
  }
  used[m]=1;prev=m;
 }
 return {N,rows,min,max,jump,ex};
};
console.log(run(200000));
```
