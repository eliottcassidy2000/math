# Program factor-bank columns while keeping the whole Rule 90 strip fixed

**Proved for a fixed admissible address mask; not a claim about which addresses an actual Gilbreath fold selects.** The empty-bank case independently recovers [Hardy’s rank obstruction](https://github.com/eliottcassidy2000/math/blob/69b145a8770ab55e3a4d19f28fa496f1057563dc/research/hardy_gilbreath_factor_bank_rank_corridors_20261214.md), with a quantitative fixed-tuple proof. The programmable column law below is the extension beyond that obstruction. The physical starting point was [the physical-radius result](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md). A fixed number of neighboring prime launches does not fix a physical radius, but one can force the entire rank window to fit inside a custom-built corridor.

## Statement

Let A be a nonempty finite set of positive half-gap addresses with C = {0} ∪ 2A admissible. Fix a number m of launches, a wheel or cache of nonzero integers, a physical padding H ≥ 0, and a minimum gap G. There are infinitely many strings p₀ < ⋯ < pₘ of **consecutive** primes, with every gap exceeding G and 2 max A, such that:

- Each named label pᵢ+2a with i<m and a∈A is composite and inside its own launch gap.
- Every marked label is coprime to the fixed cache and to **every distinct odd integer** in [p₀−2H,pₘ+2H], not just other marked labels.
- All pᵢ may be required to equal a prescribed r mod D whenever gcd(r+c,D)=1 for every c∈C. In particular D=4 allows either odd class; the half-gap parity strip is then identically zero.

For a two-sided rank-R bank take m=2R+1 and center at p_R; the following prime bounds the last bank gap. The statement rules out the model whose witnesses are fixed cache factors or distinct odd labels in those neighboring gaps. It does not rule out direct factorization, an unbounded bank, or a proof that real fold-selected masks avoid these strings.

## Proof

Use [Maynard, *Dense clusters of primes in subsets*, Theorem 3.4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09B4B08D/S0010437X16007296a.pdf#page=4) to choose a fixed k for at least m+1 prime values among k admissible linear forms; for example take the theorem with interval length x and epsilon 1/10, and then let x be arbitrarily large. Set N=k|C|. Choose an even spacing L larger than G and max C and divisible by D and every prime ≤N. Put bᵢ=iL for 0≤i<k and U=bₖ₋₁+max C.

1. For every prime ℓ≤U+2H, every prime divisor of the cache, and every prime divisor of D, choose a residue for the translate P that avoids all −(bᵢ+c) mod ℓ. If ℓ≤N, all bᵢ vanish and admissibility of C supplies a phase. If ℓ>N, there are at most N forbidden residues, fewer than ℓ. For ℓ|D use the prescribed phase mod the full power in D, which is permitted.
2. For each even offset t∈[0,U] other than the candidate bᵢ, use a distinct fresh prime qₜ larger than U+2H and every prime previously prescribed. Impose P≡−t mod qₜ. This forces P+t composite for sufficiently large P, while every P+bᵢ is coprime to qₜ since 0<|bᵢ−t|≤U.
3. CRT puts P in a fixed class r₀ mod W. The k forms Wn+r₀+bᵢ are jointly admissible: at primes dividing W each form is a unit; at primes not dividing W there are at most k forbidden residues, and all primes ≤N divide W. Their coefficients and intercepts are constants, so Maynard’s theorem yields infinitely many large n with at least m+1 prime values. No other odd integer in [P,P+U] is prime. Choose any string of m+1 consecutive successes, in order. This is a string of consecutive primes in the ordinary prime sequence, regardless of which candidate forms succeed.
4. Any marked label is at least P and at most P+U. If a distinct odd y in [p₀−2H,pₘ+2H] shares a factor ℓ with it, then ℓ divides the nonzero difference, whose absolute value is at most U+2H. Step 1 excludes every such ℓ from the marked label.

The resulting lower count from the same theorem is ≫ X/(log X)^k in dyadic intervals up to constant rescaling: taking the first m+1 successes makes any one first-prime launch arise from at most k possible translates. No positive relative density is claimed in rank space. Steps 1 and 2 serve different functions: one excludes small common factors, the other privately certifies noncandidate positions composite.

## Program any address columns

For each a∈A choose a distinct prime qₐ>max(N,max C) not dividing D or the cache. Given any subset S⊆A, one can replace coprimality between named labels by this exact gcd graph on distinct labels:
```
gcd(pᵢ+2a,pⱼ+2b) = qₐ  if a=b∈S and i≠j,
                     1   otherwise.
```
Every marked label is still composite and cache-free. Moreover a marked label in an inactive column has no witness anywhere in the padded block; in an active column a shared factor with any distinct odd label in that block can only be qₐ.

To prove this, choose L initially divisible by every qₐ², so the qₐ are all included in step 1. For a∈S replace avoidance at qₐ by P≡−2a+qₐ mod qₐ². Thus exactly the named column a has qₐ-valuation one: all other offsets in C differ from 2a by a nonzero number of absolute value less than qₐ. No candidate prime form loses its unit, and all other phases and steps remain unchanged. Any additional shared prime would divide the short nonzero physical difference and is excluded by the other avoidance constraints. The same candidate spacings, padding, and prime phase mod D work for every S, although Maynard may select different prime indices in each case. This programs 2^|A| distinct incidence graphs for m≥2 on exactly the same mod-D prime word. For D divisible by 4, the entire prime-derived Rule 90 strip is identical (zero on half-gap parity), not just a finite sample of it.

The exact integer gap tape can also coincide in a finite example. Consecutive triples (887,907,911) and (5903,5923,5927) both have raw gaps (20,4) and prime phase 3 mod 4. At address 1 the named pairs are (889,909) and (5905,5925), with gcds respectively 1 and 5. Thus even the *full* two-step integer fold cannot distinguish these factor-bank states without an absolute launch label. This is a fixture, not a claim that exact gap-pattern matching holds in the infinite construction.

## Replay in real primes

For A={1,3}, the consecutive primes (146117,146141,146161) give two marked gaps. The least prime factors of (146119,146123,146143,146147) are (23,47,59,101), all greater than the largest possible half-distance 22 in that corridor. The full-window test uses half-distance because the labels are odd. All three prime launches/endpoints are 1 mod 4.

```js
function least(n) {
  for(let d=2;d*d<=n;d++) if(n%d===0) return d;
  return n;
}
const check=(x,s)=>{if(!x)throw Error(s)};
const p=[146117,146141,146161], A=[1,3];
const got=[];
for(let x=p[0]; x<=p[2]; x++)if(least(x)===x)got.push(x);
check(String(got)===String(p) && p.every(x=>x%4===1),"consecutive primes");
const marks=p.slice(0,-1).flatMap((x,j)=>A.map(a=>{
  check(x+2*a<p[j+1],"gap");
  return x+2*a;
}));
check(String(marks.map(least))==="23,47,59,101","least factors");
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const x of marks)for(let y=p[0];y<=p[2];y+=2)
  if(x!==y)check(gcd(x,y)===1,"full odd window");
for(const [q,g] of [[[887,907,911],1],[[5903,5923,5927],5]]){
  const found=[];
  for(let v=q[0];v<=q[2];v++)if(least(v)===v)found.push(v);
  check(String(found)===String(q) && q[1]-q[0]===20 && q[2]-q[1]===4 && q.every(v=>v%4===3),"matched gap tapes");
  check([q[0]+2,q[1]+2].every(v=>least(v)<v) && gcd(q[0]+2,q[1]+2)===g,"distinct factor banks");
}
```

## Connections that changed the test

- [Divisor-period banks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md): the cover archive splits the common prime core from private factors. Here that split is reversed: private primes force compositeness while the common short core carries no witness.
- [Rooted change of size](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md): taking only Maynard’s successful forms is a deletion, not a relabeling of all candidate addresses. To retain adjacency after deletion, every off-tuple position must be forced composite first.
- [Staircase address vs. survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md): the parity layer vanishes on the constructed strips, but the fixed-address arithmetic still has a separate witness problem. This does not certify a single integer fold height, a Chan–Pak Hamilton count, or an absolute shtuka.
