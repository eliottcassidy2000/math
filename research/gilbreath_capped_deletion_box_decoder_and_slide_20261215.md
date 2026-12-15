# A rectangle counter and a sliding bijection for capped prime deletions

**Exact scope.** Work with deletion-only matching on an increasing odd-label window of length n=2q+k where q is a power of two. Keep its retained full gaps at most B. The output is the number of retained q+q tapes with matched or complemented parity-sign halves, and the subset count with original endpoints pinned. This counts actual-prime subsequences when the input is from primes, not new sequences of consecutive primes.

[The own-cap census](gilbreath_prime_deletion_tradeoff_with_original_gap_cap_20261215.md) has four consecutive source starts 195,973, 195,977, 195,991, 195,997 with exactly 86,100 pinned repairs each at q=64, c=1, k=16, B=46. **They have exactly the same 86,100 deletion sets of absolute prime labels.** The four original counts are start/tape counts, so this is not a correction to those counts. It says the four windows are not four disjoint mechanisms. The other own-cap start, 135,599, contributes 360 separate deletion sets. Across the five starts there are therefore 86,460 distinct absolute deletion sets, not 344,760. (The outlying source window is disjoint and every deletion set is nonempty.)

## The bounded predecessor rectangle

Write s for the first retained right index. At layer h starting from 0, represent the retained endpoints by i=h+a and j=s+h+b, with 0≤a≤s−q and 0≤b≤n−s−q. For each source index i precompute ℓ(i), the first index whose physical distance to i is at most B. Sorted labels let all ℓ(i) be found by one moving pointer.

On layer h−1 the legal predecessor offsets for endpoint (i,j) form one **inclusive** rectangle:

    max(0,ℓ(i)−h+1) ≤ a' ≤ a,
    max(0,ℓ(j)−s−h+1) ≤ b' ≤ b.

The upper limits are inclusive: equal offset means taking consecutive labels on that arm. Count via four two-dimensional prefix sums, then impose the sign at (i,j). Initialize all first-left positions that match s, keeping a second counter initialized only at left index 0. At the end apply the real seam gap from the last left index to s, and read the terminal-right index n−1 for pinned counts. Every tape has exactly one first-right index s, so no path is double counted.

The number of arithmetic operations is O(q(k+1)^3), since each layer and split processes (s−q+1)(n−s−q+1) cells with constant work per cell; memory is O((k+1)^2) accumulated counts. This is not a unit-cost bit complexity claim for arbitrary BigInts. Uncapped lag jumps remain an optional rejection filter, not a replacement for the cap checks. This is a banded exact-count counterpart of the [farthest uncapped decoder](gilbreath_prime_deletions_farthest_constant_lag_frontier_20261215.md), not a new claim about general constrained LCS.

## The slide and the archive link

For a pinned tape t₀,…,t_(2q−1), suppose its second retained label is the second source label. Slide the source one place right, drop t₀, append the next original source label u, and keep the exact same absolute deletions. The first q−1 parity comparisons of the new tape held before. The new last comparison is between t_q and u, which is good exactly when u has the sign of t₀. The only new consecutive gap is from t_(2q−1) to u; the cap must permit it. The move is injective, since the source and absolute deletion set uniquely specify a tape. This is the hereditary local surgery in the [October graceful and square-sum exchange archive](../05-knowledge/results/graceful_square_exchange_20261019.md), applied to a new seam with its actual endpoint and bit retained.

For the three transitions between the four sources above, the incoming primes are 197,741, 197,753 and 197,759. Their preceding gaps are 28, 12 and 6, all allowed at B=46, and each matches the sign of the outgoing prime. The exact counter, re-run with the second left label fixed to index 1, still returns 86,100 at each source. Thus the injections are bijections by equality of the target counts.

As a separate finite diagnostic, one can label each DP step by the number of gaps in source indices that skip at least one prime on either arm, and charge the seam in the same way. These nonempty skipped intervals are precisely the deletion runs when both endpoints are kept. At the 16,883 parity-zero fixture, 88 of the 132 repairs use 14 runs (one pair of adjacent deletions) and 44 use 15 runs (all isolated). At any of the four sliding parity-one fixtures, counts for 12,13,14,15 runs are 2,520,17,850,37,170,28,560. At 135,599 counts for 13,14,15 runs are 40,260,60. These are finite classifications of edited tapes, not statements about the Gilbreath wall.

### Reproduce the run profiles with the same rectangles

Use an integer polynomial instead of a scalar in each cell. Split the incoming rectangle at its topmost allowed predecessor offset on each axis, separating a'=a from a'<a and b'=b from b'<b. Each of the resulting at most four rectangles is still a prefix-sum query, and carries a factor z for each strict inequality: precisely that many arms have deleted one or more labels before the new endpoint. Initialize the pinned-left polynomial to one only at 0, and take terminal right index n−1. At the seam multiply by z if s>lastLeft+1; it is the only remaining candidate deletion run. The z^r coefficient counts tapes with r deletion runs. With degree bounded by k this uses O(q(k+1)^4) integer coefficient operations and O((k+1)^3) storage. Alternatively the scalar sum at z=1 is the unweighted counter below.

## Reproduction

The counter was also compared against all retained subsets on 2,400 synthetic odd-label fixtures with both endpoint counters checked. The literal prime slide fixture and the unchanged own-cap totals can be reproduced directly:

```js
function count(A,q,c,B,second=false){
 const n=A.length,l=Array(n);for(let i=0,j=0;i<n;i++){while(A[i]-A[j]>B)j++;l[i]=j;}
 let u=0n,v=0n;
 for(let cut=q;cut<=n-q;cut++){
 const nx=cut-q+1,ny=n-cut-q+1,w=ny+1;let P=Array((nx+1)*w).fill(0n),Q=P.slice();
 for(let a=0;a<nx;a++)if(((A[a]^A[cut])>>1&1)===c){P[(a+1)*w+1]=1n;if(!a)Q[w+1]=1n;}
 for(let h=1;h<q;h++){const R=P.slice(),S=Q.slice();for(let a=1;a<=nx;a++)for(let b=1;b<=ny;b++){const t=a*w+b;R[t]+=R[t-1]+R[t-w]-R[t-w-1];S[t]+=S[t-1]+S[t-w]-S[t-w-1];}P.fill(0n);Q.fill(0n);
  for(let a=0;a<nx;a++)for(let b=0;b<ny;b++){const i=a+h,j=cut+b+h;if((((A[i]^A[j])>>1)&1)!==c||(second&&h===1&&i!==1))continue;const ia=Math.max(l[i]-h+1,0),jb=Math.max(l[j]-cut-h+1,0);if(ia>a||jb>b)continue;const t=(a+1)*w+b+1;
   P[t]=R[t]-R[ia*w+b+1]-R[(a+1)*w+jb]+R[ia*w+jb];Q[t]=S[t]-S[ia*w+b+1]-S[(a+1)*w+jb]+S[ia*w+jb];
  }
 }
 for(let a=0;a<nx;a++)if(A[cut]-A[a+q-1]<=B){for(let b=0;b<ny;b++)u+=P[(a+1)*w+b+1];v+=Q[(a+1)*w+ny];}
 }return[u,v];
}
const p=[],M=250000,S=new Uint8Array(M+1);
for(let x=2;x<=M;x++)if(!S[x]){if(x>2)p.push(x);for(let j=x*x;j<=M;j+=x)S[j]=1;}
const F=[195973,195977,195991,195997];
for(const [first,k,c,expected] of [[16883,15,0,132n],[42751,14,0,0n],[42767,14,0,0n],[135599,16,1,360n],...F.map(a=>[a,16,1,86100n])]){
 const i=p.indexOf(first),A=p.slice(i,i+128+k),B=Math.max(...A.slice(1).map((x,j)=>x-A[j]));
 const [u,v]=count(A,64,c,B);
 if(u!==expected||v!==expected)throw Error("own cap count");
 if(F.includes(first)&&count(A,64,c,B,true)[1]!==expected)throw Error("second pin");
 if(F.includes(first)&&first!==F.at(-1)){
  const j=F.indexOf(first);if(p[i+1]!==F[j+1]||p[i+144]-p[i+143]>46||((p[i+144]^p[i])>>1&1))throw Error("slide");
 }
}
```
