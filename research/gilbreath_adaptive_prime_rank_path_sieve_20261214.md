# A prime-tuple sieve controls adaptive positive rank paths

The [nearby-rank gap sieve](https://github.com/eliottcassidy2000/math/blob/8b26f5ef2c0195f7916caee2aac1c5ca7b7be180/research/gilbreath_prime_gap_small_rank_shift_sieve_mismatch_packing_20261214.md) counts pairs for a fixed rank shift. A [rank transfer](https://github.com/eliottcassidy2000/math/blob/667890503f35dd51df19156dc0b766d0a06f3922/research/gilbreath_prime_subsequence_rank_automaton_three_sign_certificate_20261214.md) instead permits many rank shifts, which can adapt to the data. The following uses one charging and sieve box for the *whole* adaptive path, rather than summing a separate Hamming bound for each shift.

Let p be all N primes of [X,2X], L=log X, and consider T contiguous base labels p_i matched to strictly increasing retained labels q_i=p_(i+h_i) in that same prime band. Suppose 1≤h_i≤H≤L, with h_i nondecreasing. At every edge on which h_i=h_(i+1) require equality of the two gaps modulo M, with M=∞ meaning exact equality. No congruence is required at an edge where the shift increases. In particular the hypotheses hold when the labels themselves match modulo finite M. Uniformly in the chosen path and for 1≤K≤L,
```
T ≤ H+1 + O(N (1/K + K²H/L + K³H/M)).
```
The constant is absolute; the last term vanishes for M=∞. Thus for exact matching of stable gaps and H=o(L), or for modular matching with H=o(min(L,M)), there is **no positive-lag path spanning a positive fraction of the band**. For finite M in the stated regime the error fraction is O((H/L)^(1/3)+(H/M)^(1/4)), by taking K comparable to the smaller inverse term. For fixed H and desired positive fraction ε, sufficiently large fixed M (in terms of H and ε) suffices to rule out any such path of length εN for large X. No claim is made that the resulting M reaches 8.

## Charge the path once; count endpoint tuples without recording the lag

At most H edges can change lag. At a remaining edge write a=p_(i+1)−p_i, b=q_i−p_i, c=q_(i+1)−q_i. Across the path the a and c budgets are at most X apiece, because each corresponding interval is traversed in order. The stride budget satisfies Σ b≤HX: a genuine gap appears in at most H of the strides, since each stride begins at a distinct base index and covers at most H genuine gap slots. Discard at most O(N/K) edges with a or c exceeding A=ceil(KL), or b exceeding B=ceil(KHL), by the prime number theorem.

For lag ≥2 the remaining edge yields four distinct primes with offsets 0,a,b,b+c; for lag 1, b=a and the edge yields three. Write c=a+Mu, using just u=0 for exact matching; otherwise |u|≤A/M. Distinct edges of this path have distinct starting primes, so the count of tuples bounds the count of edges with no multiplicity for the different lags. The uniform Selberg bound for a fixed tuple with polylogarithmic offsets is the one used in [Chojecki, Lemma 2](https://www.ulam.ai/research/erdos852.pdf#page=2). Its mean singular series is bounded on this box by the argument of the nearby-rank note: each nonzero pairwise difference is affine with coefficient ±1 in at least one of a,b, holding u fixed, so a divisor expansion and Hölder bound their mean uniformly in M. The three-prime case has the same argument in a. Summing the upper bounds over O(AB(1+A/M)) or O(A(1+A/M)) offset choices gives, respectively,
```
O(N (K²H/L + K³H/M)),     O(N (K/L + K²/M)).
```
The second is absorbed by the first. The fixed-tuple additive errors are polylogarithmic and absorbed for large X. Add the discarded and changing edges, then convert the edges to T labels.

If the labels match modulo M, another independent bound is T≤HX/M, since each positive matched stride is at least M. Use the smaller bound; the stride estimate becomes especially useful when M≫H log X. The adaptive sieve differs from a fixed-lag union bound even when only stable gaps are matched. This is an actual-prime subsequence theorem, not a bound on parity runs in the genuine zero-lag triangle and not the Cramér-scale upper-gap bound.

## A finite path audit, including low modulus without asymptotic claims

For termwise label congruence, the longest positive-lag path can be computed in O(NH) by maintaining the best suffix length for each lag. At a permitted site take 1 plus the prefix maximum over all previous lags no larger than the new lag; restart with 1 if all those states are zero. Between one and two million there are 70,435 prime labels. The longest paths at H=64 for M=4,8,32,128,512 have lengths 126,52,18,9,4 respectively. These are exact computations with free positive-lag starting position and no endpoint lock, not estimates at arbitrary scales. The prefix-max implementation agrees with the direct transition in 1,280 small cases.

```js

function primes(N){let a=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!a[i]){p.push(i);for(let j=i*i;j<=N;j+=i)a[j]=1}return p;}
function longest(P,H,M,slow=false){
 let f=new Int32Array(H+1), best=0;
 for(let i=0;i<P.length-1;i++){
  let g=new Int32Array(H+1),pref=0;
  for(let h=1;h<=H&&i+h<P.length;h++){
   pref=Math.max(pref,f[h]);
   if((P[i+h]-P[i])%M!==0)continue;
   if(slow)g[h]=1+Math.max(...f.slice(1,h+1));else g[h]=1+pref;
   best=Math.max(best,g[h]);
  }
  f=g;
 }return best;
}
const all=primes(2000000);let tests=0,out=[];
for(let start=0;start<32;start++)for(let H=1;H<=8;H++)for(const M of [4,8,16,32,105]){
 const P=all.slice(start,start+41);
 if(longest(P,H,M)!==longest(P,H,M,true))throw Error("prefix equivalent");
 tests++;
}
const P=all.filter(p=>p>=1000000);
for(let H of [1,2,4,8,16,32,64])out.push([H,...[4,8,32,128,512].map(M=>longest(P,H,M))]);
if(tests!==1280||P.length!==70435||out[6].join()!=='64,126,52,18,9,4')throw Error('finite replay');
console.log({tests,n:P.length,out});

```
