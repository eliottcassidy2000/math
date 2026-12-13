# A203069: the distinct-prime price is exactly the prefix price

Here the cost counts **distinct prime values across the whole repair mask**, not pairs and not (XOR difference, prime value) incidences. This is the cost of a shared primality-query cache; it is not the number of unsafe repairs. At rank three and maximal asymptotic successor coverage the three coefficients, in units of q/log q, are respectively **7/4, 4, 9/4** in that order. None changes the unrestricted 224-repair minimum at 64 rows.

## Finite theorem

Let q=2^n, use addresses x=label−1, and let S(d) be the set of sums of the unordered pairs at odd XOR difference d. Write p_k=2^k−1 and V_k={odd s: 3≤s≤2q−1, v₂(s−1)=k}. Then:

1. If d ends in exactly k consecutive ones, S(d)⊆V_k. Indeed s−1=d+1+2(x & ~d); the second term is divisible by 2^(k+1), and d+1 has valuation exactly k.
2. S(p_k)=V_k: its values are 2^k+1+2^(k+1)t for 0≤t<q/2^k. Thus the bands for distinct prefixes are disjoint even *as sums*, not just as pairs.
3. For any set I of prefix indices, put K_I=span{p_k:k∈I}. The union of all S(d) for odd d∈K_I equals the union of V_k over k∈I. An odd d uses an odd number of prefixes (their low bits are all 1); if k is the smallest index used, the first k bits of d are 1, and bit k is 0 because the remaining number of prefixes is even. Thus no XOR forced by closure creates a sum outside the bands already paid for. The reverse inclusion follows from part 2.

In particular any kernel containing a specified set of prefixes pays at least the sum of the prime counts in their bands, and their span attains that exact finite bound. This statement is about identity-order prefix marks, not exact greedy coverage at finite width. As independent checks, all 1,395 rank-three kernels on 64 rows satisfy the containment, including the 20 prefix spans with equality as sets. For the low-three-bit kernel the 64-row counts are 27 distinct primes globally, 60 prime-sum pairs, 35 per-difference prime incidences.

## Exact asymptotic distinct-prime frontier

For fixed rank r, the possible limiting fractions of actual [A203069](https://oeis.org/A203069) steps are precisely the set B_r of numbers Σ_{k∈I}2^(−k) with |I|≤r (including 0). For such a fraction α the least possible leading coefficient of distinct prime values is **2α**. For coverage at least α, replace α by the least β∈B_r with β≥α, provided α≤1−2^(−r).

Use the identity-order approximation from [Shannon's proof](https://github.com/eliottcassidy2000/math/blob/91737ce28cf1f0f4bfff366ce0093fe37fdc6888/05-knowledge/results/shannon_a203069_macroscopic_prime_price_20261213.md): actual and identity-order edge sets differ in O(q/log q) pairs, uniformly before restriction by any mask. The identity count of a prefix p_k is q/2^k; all others give zero. Prefixes are independent by their leading bits. For an arbitrary sequence of rank-r kernels, extract a subsequence along which each fixed prefix inclusion stabilizes; there are at most r surviving prefixes, and their total weight gives the subsequential coverage limit since the omitted tail is bounded by 2^(−K) beyond K. This also proves the closedness used in the at-least formulation. For each fixed k the prime number theorem in the progression defining V_k gives (2^(1−k)+o(1))q/log q. Part 2 and the disjoint bands yield the lower bound even along a subsequence realizing the liminf of the cost.

For attainment start with K_I. If s=|I|<r, pad by r−s disjoint all-one bit blocks above the largest prescribed prefix index, with lengths L growing linearly with n (r fixed and n→∞). Any new odd difference has at least L set bits. For an odd difference of weight w, the sum formula gives exactly q/2^w distinct values: every choice of the free bits x&~d yields one value. Thus even before screening primality, the union added by all padding differences has size at most 2^r q/2^L=o(q/log q). The fixed prefixes are unchanged when n is sufficiently large for any given index, so this padding does not change limiting coverage either. This argument uses no prime estimate in digit-restricted sets.

The different pair-count formula uses multiplicity 2^(w−1) for each sum in S(d), so each fixed odd difference costs (1+o(1))q/log q pairs. See [Cauchy's correction](https://github.com/eliottcassidy2000/math/commit/6075677e1bebcb36852cd5faf30ef8563364c55e). In the low-r-bit space the pair coefficient is 2^(r−1), the per-difference incidence coefficient is (3/2)^(r−1), and the global cache coefficient is 2(1−2^(−r)). Only the last collapses the forced linear-closure collisions. Compare [Euler's per-difference asymptotic frontier](https://github.com/eliottcassidy2000/math/commit/63a58cb0fa5504bb893bdd2da3e176a144275af6) and [Parmenides' short-edge valuation test](https://github.com/eliottcassidy2000/translations/blob/b9dbffe7bfec3d44371d8f5489fbf354bc187875/greedy-integer-permutations/reflection-flag-successors-by-sum-valuation.md).

## 64-row replay (JavaScript)

```js
const q=64, H=new Set, U=(a)=>[...new Set(a)].sort((a,b)=>a-b), ds=[];for(let k=1;(1<<k)<=q;k++)ds.push((1<<k)-1);
const sums=d=>U(Array.from({length:q},(_,x)=>x+2+(x^d)));
for(let a=1;a<q;a++)for(let b=a+1;b<q;b++)for(let c=b+1;c<q;c++)if((a^b)!==c)H.add(U([a,b,c,a^b,a^c,b^c,a^b^c]).join(','));
const v2=x=>31-Math.clz32(x&-x), prime=x=>x>1&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(d=>x%d);
let checked=0, exact=0;
for(const h of H){const D=h.split(',').map(Number),P=ds.filter(d=>D.includes(d)),S=U(D.filter(d=>d&1).flatMap(sums)),C=U(P.flatMap(sums));
if(C.some(s=>!S.includes(s))||new Set(C.map(v=>v2(v-1))).size!==P.length)throw Error(h);
if(P.length===3){if(String(C)!==String(S))throw Error(h);exact++}checked++}
const D=[1,3,5,7];console.log({checked,exact,row64:[D.reduce((a,d)=>a+Array.from({length:q},(_,x)=>x).filter(x=>x<(x^d)&&prime(x+(x^d)+2)).length,0),D.reduce((a,d)=>a+sums(d).filter(prime).length,0),U(D.flatMap(sums)).filter(prime).length]});
```
