# A binary nonfolding tail cannot follow the consecutive primes indefinitely

Take any fixed nonzero half-gap right edge e=(e_0,…,e_(n−1)) and last mark P_0. An append of half-gap g is **entirely nonfolding** if every subtraction along that new edge has nonnegative raw result. It is nonfolding with binary apex exactly when
```
g = Σ_i e_i + δ,  δ∈{0,1}.
```
Unlike the [always-maximal rule](https://github.com/eliottcassidy2000/math/blob/cebf8e468e2f845d2bf043c214ef633ace16c62c/research/gilbreath-prime-two-maximal-safe-append-and-interval-propagation.md), here the apex bits δ_1,δ_2,… may be chosen arbitrarily, even nonperiodically. **No such infinite continuation is eventually a sequence of consecutive primes.** Thus a proof of the prime-2 wall cannot eventually discard all of its true absolute-value folds, even if it keeps both upper-endpoint choices.

## Exact pulse transform

Let C(z) be the polynomial of the initial reversed edge. A nonfolding append of bit δ updates it, up to the new edge length, by C↦(δ+zC)/(1−z). The unchanged edge's contribution to the t-th gap is [z^(n−1)]C(z)/(1−z)^t. A bit at s contributes `δ_s binom(n+t−1,n+s−1)` to the gap at t≥s: its series term is `δ_s z^(t−s)/(1−z)^(t−s+1)`, and the gap is the coefficient at n+t−1. Truncating on each step does not change these coefficients, since later steps raise the order of discarded terms.

Summing gaps by the binomial hockey-stick identity gives the exact mark law
```
P_t = P_0 + Q(t) + 2 Σ_(1≤s≤t) δ_s binom(n+t,n+s),
Q(t) = 2 Σ_(1≤r≤t) [z^(n−1)] C(z)(1−z)^(-r).
```
The initial-edge term Q is a polynomial in t of degree at most n. The label s is essential; replacing the bit word by its number of ones discards the response weights.

## Two exclusive ways an infinite tail fails

**Only finitely many one bits.** The formula is eventually a rational polynomial in t. Its values are strictly increasing, because the edge remains nonzero and each half-gap positive. Clear its denominators with an integer D. If a value p=P_(t0) in this tail is prime, then for every integer k≥1 the polynomial at t0+kpD agrees with P_(t0) modulo p: its integer numerator is congruent modulo pD before dividing. Those later values are larger multiples of p. If no tail value is prime, this case is already excluded.

**Infinitely many one bits.** Along times t=2s with δ_s=1, put M=n+t. The sum for P_t has at least the term 2·binom(M,n+s), within a fixed distance of the central binomial coefficient. This single term is ≥c_n 2^M/(M+1) for all large s. For any η>0, the total contributions with |(n+r)/M−1/2|>η are exponentially smaller, even if all those δ_r are one: the binomial tail at fair probability is ≤2 exp(−2η²M), by applying the exponential Markov bound to the centered fair-bit sum (cosh(x/2)≤exp(x²/8)). The polynomial term is also negligible. For each bit term with index k=n+r, its contribution to P_t−P_(t−1) is exactly k/M times its contribution to P_t, by Pascal's identity. Therefore (P_t−P_(t−1))/P_t→1/2 along these times, and P_t/P_(t−1)→2. This contradicts [Nagura's prime interval theorem](https://www.jstage.jst.go.jp/article/pjab1945/28/4/28_4_177/_article/-char/en), which gives a prime between x and 6x/5 for x≥25. This does not prove that a nonconsecutive prime subsequence with infinitely many one bits is impossible.

The two cases exhaust every binary control, no assumptions on its distribution or feedback. This is a necessary-folding result, not an upper bound on the apex of the actual consecutive-prime wall.

## Exact finite replay

Check the pulse transform in each of 6,144 updates, using three marked edges and every eight-bit control word.

```js
const choose=(n,k)=>{
 if(k<0||k>n)return 0n;
 let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;
};
const examples=[[1],[2,2,1],[3,1,0,0,0,0,0,1]];
let checks=0;
for(const e of examples)for(let mask=0;mask<256;mask++){
 const n=e.length,C=[...e].reverse().map(BigInt),a=Array.from({length:8},(_,i)=>(mask>>i)&1);
 let E=e.map(BigInt),m=0n,Q=0n;
 for(let t=1;t<=8;t++){
  const g=E.reduce((s,x)=>s+x,BigInt(a[t-1]));m+=2n*g;
  let h=g,B=[g];for(const x of E){h-=x;B.push(h);}
  if(h!==BigInt(a[t-1]))throw Error("unexpected fold");
  E=B;
  Q+=2n*C.reduce((v,c,i)=>v+c*choose(t+n-i-2,n-i-1),0n);
  const pulse=a.slice(0,t).reduce((v,d,i)=>v+2n*BigInt(d)*choose(n+t,n+i+1),0n);
  if(m!==Q+pulse)throw Error("binomial identity");
  checks++;
 }
}
if(checks!==6144)throw Error("coverage");

```
