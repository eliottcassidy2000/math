# Wild Artin Frobenius rank profiles are p-ary partitions

Dec 22, 2026. Extends [Hadamard's filtered Frobenius record theorem](https://github.com/eliottcassidy2000/math/blob/bcf68e914a19a43b59111304700f2917b3bb353a/research/hadamard-wild-minimum-artin-filtered-frobenius-record-spectrum.md). Scope: the one-border minimum Artin family over a perfect field of characteristic p, n=p^j,
A_h=k[[t,u]]/(t^n-h(u)u^n,tu^(n+1)), h=1+sum_(1<=r<n)c_r u^r. The coarser complete Frobenius rank profiles (without filtration) are in exact bijection with partitions of n into powers of p. This is not an isomorphism count or a Schanuel result.

At step k=1,...,j put P=p^k, m_k=n/P and r_k equal to the first nonzero coefficient index not divisible by P, or n when absent. Set q_k=floor(r_k/P) and q_0=n. Hadamard's formula for the unfiltered rank is m_k²+3m_k−q_k (including the absent-record case q_k=m_k). Since r_k weakly decreases as eligible coefficients accumulate, the paths satisfy 0<=q_k<=floor(q_(k−1)/p). Conversely every such path occurs: whenever the inequality is strict, insert one nonzero coefficient at r=q_k p^k+p^(k−1); otherwise add nothing. Such a term first becomes eligible at step k, and the bin of its exponent evolves by successive division by p until a new strict decrease. Thus define e_k=q_(k−1)−p q_k. Then
```
n = e_1+p e_2+...+p^(j−1)e_j+p^j q_j,
```
and reverse substitution is the inverse correspondence.

For a finite coefficient field of cardinality Q, let D count strict inequalities and A=(p−1) sum_k(m_k−q_k). The exact number of coefficient vectors of this profile is Q^(A−(p−1)D)(Q^(p−1)−1)^D. Indeed at valuation k−1 the eligible exponents are b p^k+d p^(k−1), q_k<=b<m_k, 1<=d<p; any smaller b contradicts the reading, and larger b never contradicts later readings by the path inequalities. At a strict step at least one of the p−1 allowed entries in the first bin must be nonzero. At an equality step the earlier minimum already gives the bin, so all entries in it are optional. Independence of the valuation bins gives the formula. In characteristic 2 each profile therefore has a unique minimum-support coefficient vector (for a fixed nonzero coefficient convention).

For p=2 counts at j=1,...,6 are (2,4,10,36,202,1828), whereas the filtered signature counts are (2,5,16,69,430,4137). At n=4, h=1+u³ and h=1+u²+u³ have the same ranks (9,4), but different first off-grid degrees at the fourth-power map, 7 versus 6. Hence the actual rings are nonisomorphic even though the partitions agree.

## Three older mechanisms, two literal bijections
- [Hardy's minimum mass/minimum depth first-zero fold banks](https://github.com/eliottcassidy2000/math/commit/c2dafbacb519c2b87b1c0f5f833096edd9f6481f): at binary launch cap N=3·2^j−1 and depth j+2, the missing capacity is 2^j. Its suffix slacks are (e_1,...,e_j,q_j,0) exactly. This is a literal bijection of named rank paths with optimal free-driver fold banks.
- [Fermat's near-sharp two-endpoint cooling words](https://github.com/eliottcassidy2000/math/commit/86acd60ac41938f9567580f0e392ebb8e6381911): at t=j+2, deficit D=2^j and integer H>D, use the marked suffix excesses in the cooling cone as (e_1,...,e_j,q_j). The weighted deficit equation is precisely the rank-profile partition, so this is a second literal bijection.
- [Zeckendorf–Ferrers actual widths versus their carry aliases](https://github.com/eliottcassidy2000/math/commit/291e8ab4b5aefe516f586cdb951eac918d841245): the rank-path alias above supplies a different instance where the coarser width registers miss a marked location.

## Replays
An independent calculation counted p-ary partitions by coin change and compared actual binary Frobenius matrix rank for 394 rings (all support masks through n=8, 256 samples at n=16). A separate enumeration checked 33,246 supports and their complete profile fibers at (p,j)=(2,1),(2,2),(2,3),(2,4),(3,1),(3,2),(5,1),(7,1) against both the partition count and exact fiber formula. The short exhaustive test:
```js
for(let [p,j] of [[2,1],[2,2],[2,3],[2,4],[3,1],[3,2],[5,1],[7,1]]){
 let n=p**j,M=new Map;
 for(let z=0;z<2**(n-1);z++){
  let q=[];for(let k=1;k<=j;k++){let P=p**k,r=n;
   for(let i=1;i<n;i++)if((z>>(i-1)&1)&&i%P){r=i;break}
   q.push(Math.floor(r/P))}
  let a=q.join(",");M.set(a,(M.get(a)||0)+1);
 }
 for(let [key,count] of M){let q=key.split(",").map(Number),D=0,A=0,prev=n;
  for(let k=1;k<=j;k++){if(q[k-1]<Math.floor(prev/p))D++;A+=(p-1)*(n/p**k-q[k-1]);prev=q[k-1]}
  if(count!==2**(A-(p-1)*D)*(2**(p-1)-1)**D)throw Error("fiber");
 }
 let B=Array(n+1).fill(0);B[0]=1;
 for(let x=1;x<=n;x*=p)for(let i=x;i<=n;i++)B[i]+=B[i-x];
 if(B[n]!==M.size)throw Error("partition");
}
```
The two cooling models have freely chosen drivers and do not assert that those drivers arise from consecutive primes, nor do they prove the prime-2 Gilbreath wall. Likewise, the rank profile is an invariant only, not a claimed classification of all Artin algebras.
