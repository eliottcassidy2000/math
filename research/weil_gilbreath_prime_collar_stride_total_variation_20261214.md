# Prime collars without a pointwise gap cap: the actual stride-variation price

[Neményi's terminal wheel bound](https://github.com/eliottcassidy2000/math/blob/07e815d9a1caa1c6aa0e90b731dc4445ea098358/research/gilbreath_terminal_prime_collar_rank_skip_wheel_bound_20261214.md) splits a genuine suffix at every gap larger than the residue modulus. Instead split only when the **integer h-step displacement changes**. Large gaps need not cost anything if the stride remains constant. This gives a uniform certificate with no cap on individual gaps, priced by variation of a genuine prime-index observable.

Let p_i be the consecutive primes, M≥2, h≥1. On n contiguous matched sites i∈[a,a+n), assume p_(i+h)≡p_i mod M. This is exactly the situation on a genuine terminal collar with total deletion shift h, counting matched labels rather than transitions. Define
```
 S_i = p_(i+h)-p_i  (positive multiple of M),
 V = sum |S_(i+1)-S_i|,
 D = #{i : S_(i+1) != S_i},
 R = max S_i .
```
In gap notation g_i=p_(i+1)-p_i one has S_(i+1)−S_i=g_(i+h)−g_i. Thus these are **changes with direction and an integer toll**, not parity mismatches or individual large gaps.

For each maximal plateau of S, let s be its constant value and ℓ(s) the least prime not dividing it. Suppose its first prime is larger than ℓ(s). If a plateau starts at b and has m matched sites, the actual prime panel p_b,…,p_(b+m+h−1) consists of h arithmetic phases, each advancing by s. In hℓ positions at least h are forced divisible by ℓ (one in each phase), and in any h(ℓ−1)+1 consecutive positions at least one is forbidden, even if all h forbidden positions are consecutive. Consequently m≤h(ℓ(s)−2). The subtraction of h is needed: m is the number of matched sites, not the length of the underlying panel.

There is a stronger situated version. For 0≤r<h, let t_r be the least positive q with p_(b+r)+qs≡0 mod ℓ. The first forbidden position on that phase is b+r+ht_r. Therefore
```
 m <= min_(0<=r<h) [r+h(t_r-1)].
```
One can minimize this further over any primes ℓ∤s with ℓ<p_b. This does not require that the longer extrapolated tape exist: an extrapolated composite is simply a ceiling on the genuine interval.

## Uniform variation bound

Put Λ=max ℓ(s) over the observed plateaux; assume p_a>Λ for the simplified uniform statements. Summing the plateau inequalities and using the modulus gives
```
 n <= h Σ_plateaux (ℓ(s)-2) <= h(Λ-2)(D+1),
 D <= V/M,      R <= S_a+V.
```
The exact situated ceilings can replace the sum of h(ℓ−2). In particular whenever Λ>2 there are at least ceil(n/[h(Λ−2)])−1 nonzero h-shifted gap differences, and each costs at least M in absolute value. The ℓ=2 case would forbid every nonempty plateau above 2 in that class, rather than a division by zero. Indeed all odd-prime differences s are even. By the elementary Chebyshev lower bound for the log of the prime product ([Rosser–Schoenfeld explicit estimates](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf)), Λ≪log(2R); every prime below ℓ(s) divides s. This yields n≪h(1+V/M)log(2(S_a+V)), without assuming a maximal gap. Bounded stride variation cannot support an infinite nonzero-shift matched collar: the stride would eventually be constant and the congruence obstruction would apply after the finitely many small primes.

Conditionally, if the actual gaps on the entire observed panel are at most G, then R≤hG, so D≥n/[C h log(2hG)]−1 and V is at least M times this bound if positive. A Cramér-scale cap G=O(log²X) would replace the logarithmic scale here by O(log(2h)+log log(3X)). Neither this implication nor the unconditioned variation theorem gives a Cramér gap bound. The lower bound is on integer differences of **h-separated first-row gaps within an aligned collar**, not on all parity or odd-divisibility runs at all depths.

## Prime checks and use

- On the eight consecutive primes 492463,492467,492487,492491,492511,492523,492551,492563, take M=8 and h=2. The six matched shifts are 24,24,24,32,40,40. The three situated ceilings are 3,1,2 and are all attained. The two changes cost V=16, exactly M each.
- Starting at 414769, six shift-9 displacements equal 120, all mod 8, and the exact ceiling is six. The mean gap in the shift block is 120/9>8; splitting at every gap over 8 obscures this constant block.
- Replay through 1,000,000 for h≤32 and M=8,16,32,64 finds 165,130 maximal matched runs of length at least two (excluding positions below the relevant ℓ), 121,982 changes and 14,550 plateaux attaining the uniform h(ℓ−2) ceiling. The run counts weight overlaps by the requested (M,h) panel separately.

The source moves are the [marked-panel distinction between Euler/Fermat residue spectra and actual primes](https://github.com/eliottcassidy2000/abstract-structures/blob/9ef8bd8d3e675b2de8d5cd3beb30f9838270e91e1/cards/marked-ray-escape/gilbreath-hot-run-two-step-cocycle.md) (compress exact equal spans, don't turn them into an infinite prime model), [actual opposite Shiu runs as protected positional markers](https://github.com/eliottcassidy2000/abstract-structures/blob/bffcc98ded74ac510d6d00ff950022b23f4f6f79/abstract-concepts/shiu-lowest-digit-band-right-edge-parity.md), and [the disjoint-span signed wheel variation viewpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/4952e2bfbeb8f0ed964e15da0e17ea998827f624/cards/marked-ray-escape/gilbreath-concave-difference-penalty-wheel-inverse.md). The new certificate prices only changes that are real on the consecutive-prime tape. It does not certify the integer wall after an altered history.

```js
function primes(N){
 const a=new Uint8Array(N+1),p=[];
 for(let i=2;i<=N;i++)if(!a[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)a[j]=1;}
 return p;
}
const p=primes(1000000), dl=new Map();
const least=s=>{let a=dl.get(s);if(!a){a=p.find(q=>s%q!==0);dl.set(s,a);}return a;};
let words=0,changes=0,sharp=0, best=null, equalLarge=null, long=null;
for(const M of [8,16,32,64])for(let h=1;h<=32;h++){
 let seq=[];
 function flush(){
  if(!seq.length)return;
  const n=seq.length;if(n>1)words++;
  let V=0,C=0,K=0,from=0,max=0,exact=0;
  for(let i=0;i<n;i++){
   const S=seq[i].s;max=Math.max(max,S);
   if(i&&S!==seq[i-1].s){V+=Math.abs(S-seq[i-1].s);C++;}
   if(i+1===n||S!==seq[i+1].s){
    const m=seq[from].i, l=least(S);
    if(p[m]<=l)throw Error("initial check");
    const bound=h*(l-2);
    if(i-from+1>bound)throw Error("plateau");if(i-from+1===bound)sharp++;
    let exactB=Infinity;
    for(let r=0;r<h;r++){
     let t=1;
     const a=p[m+r]%l;
     for(;t<l&&(a+t*(S%l))%l!==0;t++);
     exactB=Math.min(exactB,r+h*(t-1));
    }
    if(i-from+1>exactB)throw Error("phase");
    exact+=exactB;K+=bound;
    if(i-from>=1&&S>h*M&&(!equalLarge||i-from+1>equalLarge.n))equalLarge={M,h,n:i-from+1,S,exactB,actual:p.slice(m,seq[i].i+h+1),first:p[m],last:p[seq[i].i+h]};
    from=i+1;
   }
  }
  if(n>K||n>exact||V<M*C||max>seq[0].s+V)throw Error("global");
  changes+=C;
  const a={M,h,n,C,V,K,exact,first:p[seq[0].i],last:p[seq[n-1].i+h],strides:seq.map(x=>x.s)};
  if(!long||n>long.n)long=a;
  if(n>=3&&C>=1&&n===exact&&V===M*C&&(!best||n>best.n))best=a;
  seq=[];
 }
 for(let i=0;i+h<p.length;i++){const s=p[i+h]-p[i];if(s%M||p[i]<=least(s))flush();else seq.push({i,s});}
 flush();
}
console.log({words,changes,sharp,best,equalLarge,long});
```
