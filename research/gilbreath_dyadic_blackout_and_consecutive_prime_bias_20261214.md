# A permanent black wall mark and a conditional bound on near-total blackouts

**Unconditional finite witness:** the actual prime-3 half-gap wall has odd parity at depth 4,194,304. For every later first failure with a height-five origin, the rightmost strip of the first difference row would therefore need **at least 4,194,304 consecutive values that are 1 mod 3**. This is a permanent necessary condition, not a finite check of those later cones.

**Conditional analytic transfer:** the mod-4 pair bias conjecture of Lemke Oliver and Soundararajan gives a quantitative lower bound on every period of the actual *anchored* half-gap parity prefix. Combined with the [unconditional sublinear last-odd-depth bound for height five](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md), it excludes all sufficiently late arrivals from a height-five origin, conditionally. It does not supply an effective cutoff or prove Gilbreath.

## Exact dyadic witness and the permanent consequence

Let b_i be the parity of the i-th half-gap from p_0=3. A wall bit is the first entry of (1+S)^d b. At P=2^k,
```
(1+S)^P b = b + S^P b.
```
Write j_P for the smallest j≥0 with b_j≠b_(P+j). Before j_P the new row is zero, so its first j_P wall reads are zero. At j_P, the new nonzero entry has coefficient 1 in its left Pascal read. Thus P+j_P is exactly the **first** black depth at or beyond P. Unlike a scan of wall values, this uses only the initial agreement of two prime-ending strips. In the replay, j_P≤6 at all 23 tested dyadic scales through 2^22; the last three offsets are 4,1,0. In particular b_0=1 and b_(2^22)=0 give the asserted black mark.

At an even first failure with height-five origin the last black wall depth s is earlier, and the last s entries of row one must all be 1 mod 3 by the [right-edge mod-three theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/551aebd6481a82e6acce5df26c6edc46c8cb30e8/abstract-concepts/gilbreath-first-failure-terminal-mod-three-run.md). An odd height-five arrival is excluded by the [anchored row-two divisor test](https://github.com/eliottcassidy2000/math/blob/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md). Hence s≥2^22 at any such later candidate. This bound uses only a known early wall bit, not an assumption that every tested depth is binary or that the prefix behavior persists statistically.

## Conditional quantitative anti-periodicity

Let D(m) be the fraction of ones in b_0,...,b_(m−1), i.e. the frequency of switches between 1 and 3 among consecutive odd primes mod 4 in this prefix. Assume [Lemke Oliver–Soundararajan, Conjecture 1.1 for q=4 and distinct classes](https://pmc.ncbi.nlm.nih.gov/articles/PMC4978288/#s1). It gives for L=log m
```
D(m) = 1/2 + (log L + log(π/2))/(4L) + O(L^(−7/4)).
```
Indeed add the two directed switch counts as in their conjecture. Its second coefficient contains log(2π)−2log 2 = log(π/2). The unconditional prime number theorem normalizes by m, and log p_m=L+log L+O(log L/L); converting variables only adds an error O((log L)^2/L²). Excluding the prime 2 and any difference in endpoint conventions changes at most O(1) pairs.

If the first N terms have period P≤N, put M=P floor(N/P). Then **D(M)=D(P) exactly**: they contain a whole number of cycles. Also M≥N/2. A bounded P cannot occur along unbounded N: for a repeated bounded P, the formula would force D(P)=1/2 by the limit, but D(M)>1/2 for all sufficiently large M. So along any possible sequence of large periodic prefixes, P→∞.

Put a=log P and B=log M, and f(z)=(log z+log(π/2))/(4z). Equality of the means gives f(a)/f(B)=1+o(1) since each asymptotic error is little-oh of its bias. If a≤B/2, monotonicity of f for large z gives f(a)≥f(B/2)∼2f(B), a contradiction. Now a≥B/2 and |f(a)−f(B)|=O(B^(−7/4)). On [B/2,B], −f'(z) is bounded below by a positive constant times log B/B². Thus B−a=O(B^(1/4)/log B), or, using M≥N/2,
```
log(N/P) = O((log N)^(1/4)/log log N).
```
In particular no period P≤N^θ for a fixed θ<1 is possible for all sufficiently large N under this conjecture. This transfer works for any period, not just a dyadic one. It uses the *drift* in switch frequency; the bare limiting frequency 1/2 or mere nonperiodicity is insufficient. An alternative weaker input, a leading nonzero bias of size log log m/log m with little-oh relative error, already excludes all fixed θ<1 by comparing a≤θB and using f(a)/f(B) bounded above 1.

Now let d be the wall depth and s its most recent odd depth. If all wall bits s+1,...,d are zero, invert the left Pascal read of row s+1 on the d-cone. This gives a completely even row s+1 there, so at P=2^ceil(log2(s+1)) the entire row still vanishes when P≤d. The first N=d+1 top bits therefore have period P. If P>d, then s is already a positive proportion of d. In the remaining case apply the conditional bound with P≤2(s+1). In particular s is not O(d^θ) for any fixed θ<1. For a height-five orange arrival, the [prime-string marker bound](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md), based on [Maynard's short-interval theorem](https://arxiv.org/pdf/1405.2593#page=3), forces just such an s with θ>7/12. Therefore, under the stated pair-bias conjecture, there are at most finitely many height-five arrivals. The near-total off-wall ramp models need not have the actual prime switch-frequency drift.

## Exact prime replay

```js
function dyadicWitness(K=22) {
 const P=2**K, N=P+64,L=73000000,A=new Uint8Array((L>>1)+1),b=new Uint8Array(N);
 for(let p=3;p*p<=L;p+=2)if(!A[p>>1])for(let j=p*p;j<=L;j+=2*p)A[j>>1]=1;
 let p0=3,n=0;
 for(let p=5;p<=L&&n<N;p+=2)if(!A[p>>1]){b[n++]=((p-p0)>>1)&1;p0=p;}
 if(n!==N)throw Error("short sieve");
 const V=[];let B=0;
 for(let n=1;n<=P;n++){B+=b[n-1];if((n&(n-1))===0){
  let m=n;while(m<N&&b[m]===b[m-n])m++;
  V.push([n,B,m===N?null:m-n,b[m-n],b[m]]);}}
 return {last:p0,V};
}
const z=dyadicWitness();
if(z.last!==71379767 || String(z.V.at(-1))!=="4194304,2337941,0,1,0" ||
   Math.max(...z.V.map(x=>x[2]))!==6) throw Error("bad dyadic audit");
console.log(z);
```
