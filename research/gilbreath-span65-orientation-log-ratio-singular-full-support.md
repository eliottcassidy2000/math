# The span-65 orientation ratio has a singular, full-support limiting law

For the two span-65 tapes
```
A=(0,2,15,18,29,32,54,65),   B=(0,2,14,20,27,33,54,65),
```
compare the two marked-site singular series at signed half-spacing d and −d. Fix one of the spacing classes mod 105 where both orders are admissible: 0, 30, or 75. Normalize each order by its own class mean, as in the [negative-covariance note](https://github.com/eliottcassidy2000/abstract-structures/blob/9f679a57984b68caf6ce9107783d572448319c8a/abstract-concepts/gilbreath-span65-orientation-negative-covariance.md). The logarithm of the ratio of the two normalized series has a limiting distribution as d runs through the positive spacings in the class.

**The limit is symmetric and non-atomic, has full support on the real line, and is carried by a set of Hausdorff dimension zero.** In particular each normalized order wins on exactly half the spacings asymptotically. Conditioning on any finite compatible spacing wheel still leaves positive probability for either order to win, even without normalization. This is a statement about the Euler-product weights, not about which order is more likely to occur as actual consecutive primes.

## Local coordinates and the limiting law

For p>7 let a_p=|A mod p|, b_p=|B mod p| and I_p(h)=|A mod p ∩ (B+h mod p)|. The normalized local ratio is
```
(p−a_p−b_p+I_p(h))/(p−a_p−b_p+I_p(−h)).
```
The constants from 2,3,5,7 cancel after class normalization. The denominators are positive: at 11 and 13 the minimum numerator is respectively 1 and 4 by direct enumeration; for larger primes p≥17 use a_p+b_p≤16. The odd-prime factors are unchanged on doubling the offsets and spacing. Let Z_p be the log of this ratio at an independent uniform residue h mod p. Then Z_p is symmetric. At p>130 all distinct integer cross-differences remain distinct, and the exact distribution is:
```
Z_p = 0                         with probability 1−48/p,
Z_p = ±log((p−15)/(p−16))        with probability 17/p for each sign,
Z_p = ±log((p−14)/(p−16))        with probability  4/p for each sign,
Z_p = ±log((p−14)/(p−15))        with probability  3/p for each sign.
```
Thus E|Z_p|=O(p⁻²), and the independent series Z=ΣZ_p is almost surely absolutely convergent.

To compare with ordinary averaging over d, truncate at a fixed prime cutoff P and use CRT. For d>65, a prime above N+65 cannot change the ratio at any spacing d≤N; beyond 130 the nonzero terms occur only when p divides one of finitely many nonzero d−h with |h|≤65. The number of such d in the fixed spacing class is O(N/p+1) per h, and each log term is O(1/p). The mean absolute truncation error is therefore O(Σ_(p>P) p⁻² + N⁻¹Σ_(p≤N+65) p⁻¹), uniformly for the three classes. The finitely many spacings d≤65 are omitted. Let N tend to infinity and then P to infinity; bounded Lipschitz tests give convergence to Z. This is the shifted-residue version of the independent-prime method for distributions of [additive arithmetic functions](https://combinatorica.hu/~p_erdos/1946-06.pdf).

## No atoms, but no finite wheel decides the order

Since Σ 48/p diverges, almost surely infinitely many coordinates Z_p are nonzero. Condition on the whole sequence of absolute values. The signs at nonzero positions are independent fair signs. For any n nonzero positions with positive absolute weights, the choices of positive signs producing a fixed sum form an antichain: strict inclusion strictly increases the sum. The probability of a single value, conditioning also on all other signs, is at most binomial(n,floor(n/2))/2^n. This tends to zero. Symmetry now implies equal winning densities by weak convergence.

The support is still all of R. For p sufficiently large the positive value log((p−15)/(p−16)) is selectable, tends to zero, and its sum over primes diverges. After any finite cutoff, sum finitely many such positive values to approximate a positive target arbitrarily closely; use negatives for a negative target. Assign zero at the other primes up to that point. This finite cylinder has positive probability. The remaining tail can be made small with positive probability by its vanishing mean absolute size; it is independent of the selected cylinder. This argument works after fixing any finite prime-power wheel, since CRT leaves all remaining primes independent upon passage to the limiting law. It also allows an arbitrary fixed shift, including the logarithm of the ratio of the two unnormalized class means.

## A full-mass set of dimension zero

The proof uses empty stretches of the **activated** primes, not intervals having no primes. For the realized vector (Z_p)_(p≤x), let J_x be the negative logarithm of its cylinder probability. Its expectation is the sum of the one-prime entropies. Beyond 130 these are O(log p/p), and the elementary Chebyshev bound for the primes gives E J_x ≤ C log x for some absolute C. Finite initial terms are absorbed in C. Consequently there are at most x^(3C) prefix cylinders with J_x≤3C log x, since each has probability at least x^(−3C).

Fix an integer L≥2 and choose x_n=exp((L+1)^n). The event E_n that there are no activated coordinates at x_n<p≤x_n^L has a probability bounded below by a positive constant depending on L but not n. Indeed the product of (1−48/p) over this range is bounded below using Σ_(x<p≤x^L) 1/p=O(1+log L), again by Chebyshev and partial summation. Ignore a finite initial segment if needed. E_n is independent of J_(x_n), and Markov's inequality gives P(J_(x_n)≤2C log x_n)≥1/2. Hence the events E_n together with this information bound have limsup probability bounded below by a positive constant. In particular
```
liminf over n with E_n of J_(x_n)/log x_n ≤ 2C
```
has positive probability. It is a tail event: changing finitely many coordinates adds just a finite constant to J_(x_n) and affects no later E_n. The zero-one law makes the probability one. Therefore almost surely there are infinitely many n for which E_n holds and J_(x_n)≤3C log x_n.

The expected absolute tail beyond x_n^L is O(x_n^(−L)). Markov and Borel–Cantelli show that this tail is eventually at most x_n^(−L/2) almost surely. At each of the infinitely many good n, Z lies within that radius of one of the at most x_n^(3C) prefix sums, since the middle block vanishes. For every s>6C/L the sum over n of the s-cost of these interval covers converges. Their limsup is a full-mass set of Hausdorff dimension at most 6C/L. Intersect over all integer L≥2 to obtain a full-mass set of dimension zero. The topological support remains the whole line; a full-mass set and the topological support are different objects.

## Exact local audit

~~~js
const A=[0,2,15,18,29,32,54,65], B=[0,2,14,20,27,33,54,65], I=new Map();
for(const a of A)for(const b of B)I.set(a-b,1+(I.get(a-b)||0));
const C=new Map();
for(let h=-65;h<=65;h++){
 const a=I.get(h)||0,b=I.get(-h)||0;
 if(a!==b)C.set(a+":"+b,1+(C.get(a+":"+b)||0));
}
for(const [key,n] of [["1:0",17],["0:1",17],["2:0",4],["0:2",4],["2:1",3],["1:2",3]])
 if(C.get(key)!==n)throw Error(key);
if(C.size!==6)throw Error("extra case");
for(const [p,min] of [[11,1],[13,4]]){
 const a=new Set(A.map(z=>z%p)),b=new Set(B.map(z=>z%p));
 const sizes=Array.from({length:p},(_,h)=>new Set([...a,...[...b].map(z=>(z+h)%p)]).size);
 if(p-Math.max(...sizes)!==min)throw Error(p);
}
~~~
