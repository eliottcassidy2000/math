# The actual odd-prime parity tape passes every fixed-density independent-mark test

**Result.** Let (b_i=((p_{i+1}-p_i)/2)\bmod 2), with (p_0=3) and the (p_i) consecutive odd primes. Let (c_j=(\Delta^j b)_0) over the binary field, and let (k_N) be the least depth at which the whole length-(N) binary prefix folds to zero (the empty row at depth (N) is allowed). Unconditionally (k_N\gg_\tau N^\tau) for every fixed (0<\tau<1). In particular the independent-mark series \(\sum_{N\ge1}\theta^{k_N}\) converges for **every fixed** (0<\theta<1) on the genuine prime parity tape. Under the hypotheses of the [cap-three criterion](https://github.com/eliottcassidy2000/math/blob/7aece1971a0c3f58ab03fff506435a2214bd450d/research/gilbreath-cap-three-fixed-parity-random-marks-exact-series-criterion.md), its independent random mark model therefore has positive probability of an indefinitely safe wall for every such density. This is a transfer of an existing unconditional prime-aperiodicity theorem, not a new prime-distribution theorem or a statement about the genuine integer heights.

## Exact transfer

Finite Newton inversion gives (b_i=\sum_{j\le i}c_j\binom{i}{j}) in the binary field. The fold maps the (j)-th binomial sequence to the ((j-1))-st and sends the constant to zero. These sequences are triangular on the shortened row. Thus the whole row at depth (d) vanishes exactly when every (c_j) for (d\le j<N) is zero. This gives (k_N=1+\max\{j<N:c_j=1\}) (zero if none). In particular the first bit is 1.

If (P) is a power of two, raising (1+S) to (P) over the binary field gives (1+S^P), for forward shift (S). Hence (k_N\le P) is **equivalent** to a period-(P) match everywhere it can be compared in the finite prefix. It follows that the least dyadic period is the first power of two at least (k_N); no assumption about the least ordinary (nondyadic) period is made. On the prime tape, [Littlewood’s unconditional anchored mismatch theorem](https://github.com/eliottcassidy2000/math/blob/f9fca12cac1bc2f8fff5ce18f7e8f3e9326a8a8f/research/gilbreath_unconditional_anchored_prime_mismatch_gaussian_centering_20261214.md) excludes every (P\le N^\tau) for all sufficiently large (N). Taking the largest dyadic (P\le N^\tau) gives (k_N>P>N^\tau/2) (the nonstrict lower bound at a power-of-two endpoint also suffices). The stronger [forward-mismatch count](https://github.com/eliottcassidy2000/math/blob/7297b2e67499486061be2ee43dcd7818f23f76de/research/gilbreath_half_gap_phase_defects_many_mismatches_20261214.md) controls how many entries in each such dyadic row remain odd, but is not needed here.

Consequently the [critical independent-mark density](https://github.com/eliottcassidy2000/math/blob/a8d6a0db2aa6aa48347c088565418ccfae5ddfc3/research/gilbreath-fixed-parity-exact-threshold-and-clustered-dependence.md) is exactly 1 on the actual input parity. For any (	au) as above and all sufficiently large (M), the tail is bounded by (\sum_{N\ge M}\exp(-\tfrac12 |\log\theta| N^\tau)). This gives no effective onset from the cited theorem, and no claim of safety at density 1. With dependent marks the series need not decide safety. With the integer prime-gap heights, an interior mark is not independently sampled at all. The result neither bounds prime gaps nor controls divisibility by odd primes.

## Exact parity replay, through 16,777,216 consecutive half-gaps

The last prime is 310,248,343. The longest zero plateau in (c_j) has length **24**, attained only at the zero-based indices **1,451,839 through 1,451,862**. This extends the [four-million census](https://github.com/eliottcassidy2000/math/blob/98f26597ddfb0b0cbc4b20a512a48ad3864e7c19/research/gilbreath-actual-prime-pascal-plateaus-four-million.md); it is finite, not a bound on all future plateaus. Dyadic-prefix pairs ((N,k_N)): 2097152:2097152, 4194304:4194304, 8388608:8388608, 16777216:16777215.

```js
const N=1<<24, X=310248343, composite=new Uint8Array((X+1)>>1);
for(let p=3;p*p<=X;p+=2) if(!composite[p>>1])
  for(let i=p*p;i<=X;i+=2*p) composite[i>>1]=1;
const c=new Uint8Array(N);
let n=0,last=3;
for(let p=5;p<=X;p+=2) if(!composite[p>>1]){
  c[n++]=((p-last)>>1)&1; last=p;
  if(n===N)break;
}
if(n!==N||last!==X) throw Error("prime count or endpoint");
for(let h=1;h<N;h*=2)for(let b=0;b<N;b+=2*h)
  for(let i=b+h;i<b+2*h;i++) c[i]^=c[i-h];
let longest=0,starts=[],left=0,k=0,dyadic=[];
for(let i=0;i<=N;i++){
  if(i===N||c[i]){
    const run=i-left;
    if(run>longest){longest=run;starts=[];}
    if(run===longest)starts.push(left);
    left=i+1;
    if(i<N)k=i+1;
  }
  if(i<N&&((i+1)&i)===0)dyadic.push([i+1,k]);
}
console.log({last,longest,starts,dyadic});
```

The subset XOR transform computes all Newton coefficients in (O(N\log N)) binary operations by Lucas's theorem: (c_i=\bigoplus_{j\subseteq i}b_j). It shares the direct-versus-shadow distinction from the archived [March boundary inventory](https://github.com/eliottcassidy2000/math/blob/1a38a3db9790ddc1469be1901c9dfaa63ee634f2/05-knowledge/results/shadow_revolution_s102.out), the distinction between an observer and its omitted data in the [July ramification reduction](https://github.com/eliottcassidy2000/math/blob/a1dd9eccadd3a153fe1b3e7930abd6c80093e2aa/01-canon/theorems/THM-2469-degree-twenty-two-CD-plane-coprime-weight-ramification-closure.md), and the [toothpick correction’s](https://github.com/eliottcassidy2000/math/blob/e30c89e9fcdcec937dd5d2a816491254a266edec/05-knowledge/results/session149_tournament_spectrum_20261103/toothpick/CORRECTION.md) separation of an equivalence on one carrier from an asserted equivalence on a larger one. Here inversion is exact on the **binary** carrier, not on the integer carriers or their coupled mark processes.
