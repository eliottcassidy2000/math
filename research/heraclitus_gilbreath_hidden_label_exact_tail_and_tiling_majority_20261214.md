# Exact Gilbreath tail budgets with hidden newest labels

At prime **7,754,081**, hide the newest **65,536** mod-4 prime labels. The other labels still force **32,712** drivers equal to 2 mod 4 in the last quarter of the even right edge, and **81,844** in the last half, for **every** binary completion. Both floors are exact. This is a label-erasure certificate on one fixed prime prefix, not a claim that every completion is prime or that future hot events always cool.

The observer complements the [permanent projection floor](https://github.com/eliottcassidy2000/math/blob/9ffd6f1ae36a6357abe085d09efc6f59fca401cf/research/heraclitus_gilbreath_permanent_binary_budget_by_projection_coverage_20261214.md), the [sparse hot-event ledger](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/research/heraclitus_gilbreath_sparse_hot_event_cooling_and_pascal_jumps_20261214.md), and [Euler's select step](https://github.com/eliottcassidy2000/abstract-structures/blob/a735550c65383937eacdafacdabd19d6a328b801/cards/marked-ray-escape/gilbreath-lazy-cutoff-excess-and-parity-select.md): it answers how sharply *old label information alone* supplies a tail even if later labels are unavailable.

## Recurrence, with arbitrary per-order costs

Index odd primes q_0=3 and write b_j=(q_(N−j)−1)/2 mod 2, for 0≤j≤N. The Pascal transform c=P b has c_k equal to the parity of the kth half-height driver, by Lucas after reducing the difference rule. For k≥1, c_k=1 pays two units in the original heights. The first t coordinates of b are the hidden newest labels. Size the array at the next power of two, padding b above N with zeros and giving orders above N zero cost. Lower orders do not depend on the padding.

For each order i allow two independent nonnegative costs w_i(0),w_i(1); counting paid drivers on a specified band just sets w_i(1)=1 there. Minimize their sum. For a half-size h, the inverse transform on coefficient halves (x,y) is (P x,P(x XOR y)); the Pascal matrix is involutive over F2. Let z=x XOR y.

- If t≥h, x is unconstrained by the low label half. Replace the paired costs by g_i(z)=min_x[w_i(x)+w_(h+i)(x XOR z)] and recurse on the high label half, with t−h hidden.
- If t<h, the high label half is fixed, so compute z as its Pascal transform and replace the pair by g_i(x)=w_i(x)+w_(h+i)(x XOR z). Recurse on the low half, with the same t.
- An entirely fixed half transforms and scores; an entirely free half minimizes each remaining cost independently. Recording each binary minimizing choice reconstructs an attaining completion.

The cost is O(D log D) at padded length D. The recursion is exact for underdetermined independent binary labels, not a statistical approximation.

An information cutoff: if the number L=N+1−t of known oldest labels is at most the starting order T, the best guaranteed number of paid drivers at orders T,...,N is always zero. The first T Newton basis functions can interpolate those L consecutive reversed labels: the first L functions restrict invertibly to any L consecutive indices by binomial translation and the unitriangular Newton matrix. Conversely if L>T, the first T functions have rank T on this interval; among uniform independent visible label patterns the fraction that admit a zero tail is exactly 2^(T−L). Thus a worst-case positive floor is impossible without some known-label overlap beyond T, although special patterns with overlap can still have floor zero.

## Two-bank and four-bank tiling dictionary

When t=M is a power of two, the hidden contribution depends only on k mod M, with one freely chosen complement bit per lane. Zero-fill the hidden labels and group selected orders into aligned banks. If lane i contains h_i ones out of B banks, its exact cost is min(h_i,B−h_i). The minimum is the sum over lanes. This realizes the local majority term of the half-/quarter-tiling comparison on the *same kind of binary panel*, but no bridge term appears: all lane choices are independent.

Here is the precise difference if adjacent lane choices are additionally coupled by marked XOR constraints. Let x_i be the complement chosen for lane i and impose x_i XOR x_(i+1)=s_i on selected adjacent pairs. In each connected interval, transport every strict majority's preferred bit to the left endpoint using the prescribed intervening XOR. Give each such preference weight |B−2h_i|; a tie has weight zero. If W_0 and W_1 are the two transported weight totals, the extra cost for that interval is exactly min(W_0,W_1). A root orientation violates exactly the opposite class, so no other cost is hidden. In particular, if immediately adjacent strict lanes agree with their marked relation, a conflict is possible only when two successive strict lanes in the interval are separated by ties that transport opposite preferences. This is a controlled model for the bridge rule, not an identification of all tournament tilings with a prime panel. Here the marks constrain the Pascal lane choices; they are not automatically present in the original prime read.

As a calibration only, under independent fair prime-label replacement the unmarked lane minima are independent with the distribution min(X,B−X), X binomial(B,1/2), because the quotiented coefficient vector is uniform modulo the lane flips. For the nested two-bank and four-bank minima, the one-lane variances are 1/4 and 7/16, and covariance 1/8 (correlation 1/sqrt(7)). The corresponding expected totals at M=65,536 are 32,768 and 81,920. This is not an independence assumption about actual primes.

## Sieve replay

The general recurrence agreed independently with 2,000 small weighted brute-force tests. The exact prime fixtures are:

| Endpoint prime | Labels hidden | First order | Guaranteed paid | Actual paid |
|---:|---:|---:|---:|---:|
| 7,754,081 | 65,536 | 393,216 | 32,712 | 65,270 |
| 7,754,081 | 65,536 | 262,144 | 81,844 | 130,744 |
| 7,072,057 | 60,155 | 360,926 | 27,439 | 60,345 |

```js
function pas(a){
 a=a.slice();
 for(let h=1;h<a.length;h*=2)for(let i=0;i<a.length;i+=2*h)
   for(let j=0;j<h;j++)a[i+h+j]^=a[i+j];
 return a;
}
function price(b,t,w0,w1){
 const d=b.length;
 if(!t)return pas(b).reduce((v,x,i)=>v+(x?w1:w0)[i],0);
 if(t===d)return w0.reduce((v,x,i)=>v+Math.min(x,w1[i]),0);
 const h=d/2,A=new Int32Array(h),B=A.slice();
 if(t>=h){
   for(let i=0;i<h;i++){
     A[i]=Math.min(w0[i]+w0[h+i],w1[i]+w1[h+i]);
     B[i]=Math.min(w0[i]+w1[h+i],w1[i]+w0[h+i]);
   }
   return price(b.slice(h),t-h,A,B);
 }
 const z=pas(b.slice(h));
 for(let i=0;i<h;i++){
   A[i]=w0[i]+(z[i]?w1:w0)[h+i];
   B[i]=w1[i]+(z[i]?w0:w1)[h+i];
 }
 return price(b.slice(0,h),t,A,B);
}
const sieve=new Uint8Array(7754082),p=[];
for(let i=2;i<sieve.length;i++)if(!sieve[i]){
 if(i>2)p.push(i);
 if(i*i<sieve.length)for(let j=i*i;j<sieve.length;j+=i)sieve[j]=1;
}
for(const [N,t,T,p0,v,f] of [
 [524287,65536,393216,7754081,32712,65270],
 [524287,65536,262144,7754081,81844,130744],
 [481234,60155,360926,7072057,27439,60345]]){
 const d=2**Math.ceil(Math.log2(N+1));
 const b=Uint8Array.from({length:d},(_,i)=>i<=N?(p[N-i]>>1)&1:0);
 const w0=new Int32Array(d),w1=w0.slice();w1.fill(1,T,N+1);
 if(p[N]!==p0||price(b,t,w0,w1)!==v||
   pas(b).reduce((s,x,i)=>s+x*w1[i],0)!==f)throw Error([N,t,T]);
}
```

Neither exact minimization nor the finite tail counts locate the actual moving hot cutoff at all depths or give an unconditional bound on remaining heat.
