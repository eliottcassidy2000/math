# A single prime-degree clock can erase an entire bank from the denominator

Extend [Shannon's graph-power arithmetic clocks](https://github.com/eliottcassidy2000/math/blob/c7ea8be8f9db6668526e067368711eeb7a89373c/05-knowledge/results/shannon_graph_power_rarity_exponent_arithmetic_clocks_20261212.md) and [Euler's first-field scalar budgets](https://github.com/eliottcassidy2000/math/blob/588680229287d44a5b416171a94b0846e81aba2b/05-knowledge/results/euler_fermat_first_field_marked_extension_budget_20261212.md). Denominator erasure does not mean equality of the underlying rational exponents.

For p prime put B_p=2^p−1. Take any finite set S of **odd prime degrees**. There exist infinitely many larger prime degrees r such that the reduced denominator of
```
alpha(B_r · product_(p in S) B_p)
```
is exactly B_r: every old degree disappears from that denominator. Consequently pairwise independence of the clocks is not enough for denominator decoding. The separate least-extension mark recovers every erased prime degree, without using an integer factorization of B_p.

## Erasure via a triangular CRT assignment

Every nontrivial divisor of B_p has order p. Distinct prime degrees give coprime B_p and independent divisibility events on the sampled degree. Therefore
```
alpha(B_p) = A_p/B_p,  A_p=((p−1)B_p+1)/p,    gcd(A_p,B_p)=1
```
and the alpha values multiply. The integer A_p is well-defined since B_p≡1 mod p; also p is coprime to B_p.

For r larger than every prime factor of the old B_p, it suffices for full erasure to impose A_r≡0 mod B_p simultaneously. Given r≡s_p mod p, this is the congruence
```
r ≡ 1 − (2^s_p−1)^(-1)   mod B_p.
```
Take 2≤s_p≤p−1. The inverse exists: gcd(2^s−1,2^p−1)=2^gcd(s,p)−1=1. The specified residue is neither 0 nor 1 modulo any prime dividing B_p, since 2^s≡2 or 2^s≡1 there would force s≡1 or 0 mod p. Every prime divisor ell of B_p is 1 mod p, hence bigger than p. Process p in increasing order. If r mod p is already constrained by a previous B_q, take that forced residue s_p; it is neither 0 nor 1. If not, take s_p=2. Assign the new B_p residue. As the B_p are pairwise coprime and have no smaller prime divisors, this adds no incompatible old condition. The resulting CRT class is reduced, so Dirichlet's theorem gives infinitely many larger primes r in it. Taking r also larger than the numerator prime factors of all A_p leaves no common factor between B_r and the old numerators: every prime dividing B_r is larger than r. This proves exact equality of the reduced denominator.

For p=3 and r=17, A_3=5 and A_17=123361 is divisible by 7. The combined alpha is **88115/131071**, whose denominator would not reveal the old degree three. One can erase degrees 3 and 5 simultaneously using r=12113; the script checks the modulus exactly. Degree two is different: B_2=3, and no A_p for another prime degree is divisible by 3. For p≠2,3 the odd p gives B_p≡1 mod 3, so A_p≡1 mod 3. The exceptional p=3 has A_3=5.

## The extension mark distinguishes the erased clock

For a general odd power M, let a nonzero scalar lambda in F_Q have multiplicative order o. In any finite cyclic group, an element of order o can be an Mth power iff its order is supported by an available root order. Equivalently for each prime ell|gcd(M,o) the group must have ell-adic size at least v_ell(M)+v_ell(o); primes dividing M but not o can be omitted from the chosen root order. Taking the group order Q^b−1 and using odd-prime lifting gives the exact smallest relative extension
```
b_min = product_(ell|gcd(M,o)) ell^max(0, v_ell(M)+v_ell(o)−v_ell(Q−1)).
```
All such ell already divide Q−1, so no unrelated first-field clock can increase this least extension. This specializes both to the saturated quotient order and to Euler's unsaturated top-power gaps.

For the mixed bank M=product B_p including the new degree, check any prime field degree j. If j is not in the bank the gcd of M and 2^j−1 is one, so every scalar has cost one. If j is in the bank, Q−1=B_j and the valuations of M there are exactly those of B_j. Therefore the cost is the scalar's order o. In that first field every scalar other than 0 and 1 has exact degree j, so each cost k>1 dividing B_j appears in exactly φ(k)/j irreducibles, and no exact-degree scalar has cost one. Thus the marked extension budget identifies all prime degrees in the bank even when the denominator of the global decay exponent shows just one. This is the prime-degree Mersenne counterpart to the first Fermat-field budget, not a primality criterion for either family.

## Exact unpeeled precision transport beyond a fixed bit budget

For the distinct [Mersenne padding precision problem](https://github.com/eliottcassidy2000/math/blob/9e2cf697f380cb7242445cf59c5b0dd5a6906150/05-knowledge/results/hadamard_mersenne_padding_precision_erasure_law_20261212.md), the unpeeled law has an exact finite truncation, complementary to [the growing peel estimate](https://github.com/eliottcassidy2000/math/commit/fe422f2a802e98fe52282a24b5dd274e73117dd4). Let TV_b(Y) be the quantized total variation with b integer bits and fresh prime degrees through Y. Then for Y≥b≥1,
```
TV_b(Y) = TV_b(b) · product_(b<p≤Y, p fresh) (1−1/p).
```
Indeed any active prime degree p>b forces W≥2^p−1>2^b, so both old reciprocal observations round to zero. Those states give exactly the same atom at zero, not just an upper TV bound. If all larger clocks are inactive, independence gives precisely the original experiment truncated at b. In particular the exact kernel for *fixed* b gives a definite prefactor of 1/log Y rather than only a zero limiting fraction.

When b→∞, the active clocks through b have expected total log2 length at most π(b), since each contributes less than p bits with probability 1/p. The finite erasure sandwich in Hadamard's note and Markov's inequality yield TV_b(b)=TV_old(1+O(1/log b)) for fixed old reads. Thus the exact identity has the relative asymptotic TV_b(Y)=(1+O(1/log b)) TV_old log b/log Y uniformly for Y≥b→∞, including subpower b. This does not identify the old clocks from the scalar *mean*: the denominator erasure above is a different observation.

```js
const B=p=>(1n<<BigInt(p))-1n, A=p=>(BigInt(p-1)*B(p)+1n)/BigInt(p);
function gcd(a,b){return b?gcd(b,a%b):a;}
function prime(p){if(p<2)return false;for(let i=2;i*i<=p;i++)if(!(p%i))return false;return true;}
for(const [S,r] of [[[3],17],[[3,5],12113]]){
 if(!prime(r))throw Error('auxiliary degree');
 let x=A(r),y=B(r);for(const p of S){x*=A(p);y*=B(p);}
 if(y/gcd(x,y)!==B(r))throw Error('not erased');
 console.log(S,r,'reduced denominator exactly 2^r-1');
}
```
