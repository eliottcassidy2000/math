# The logarithmic scale of A203069 double-miss packing

The [exact collar test](https://github.com/eliottcassidy2000/math/blob/20af6dc1a5f0408a722626050503e2cef5168bf0/research/erdos_a203069_double_blind_second_pair_and_prime_collar_20261213.md) reduces all noninitial double misses to a translation of eleven prime offsets
```
B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}
```
with both exterior sites p−36 and p−34 composite. The [exact small-cluster table](https://github.com/eliottcassidy2000/abstract-structures/blob/2188722b2ce4e6154dc7e66b0eeece5998236826/matrix-tournament/a203069-double-miss-cluster-packing.md) uses joint compatibility at all small primes. Here is the large-k scale:

1. Every interval of length L contains O(L/(log L)^11) actual double-miss centers, uniformly in its location. Thus any cluster of k actual centers has diameter Ω(k(log k)^11).
2. Among k-center patterns whose joint prime core is admissible, the minimum possible diameter is Θ(k(log k)^11), even if the construction must force both collars composite at each center using only fixed wheel primes.
3. Under the prime-tuples conjecture, the upper bound in (2) is realized by actual double misses, infinitely often for each fixed k. The existence of arbitrarily large actual clusters is not proved unconditionally.

Admissibility of a finite set of required offsets means that it does not exhaust the residue classes modulo any prime. This is a condition on the whole union of offset sets, not pairwise compatibility.

## The uniform upper sieve

For an admissible pattern A+B, choose any one omitted residue ρ_p modulo each prime p>42. Every center c∈A then avoids the eleven distinct residues ρ_p−B. The following upper estimate for arbitrary forbidden sets of eleven residues is uniform in all choices of the residues, so it bounds every admissible pattern at once. For actual prime centers use the forbidden set −B instead, ignoring at most z+30 small centers where a number required prime could equal a sieve prime ≤z.

Write g(p)=11/p and h(p)=g(p)/(1−g(p)), extended multiplicatively on squarefree products of primes 42<p≤z. For a squarefree d let I_d(x) indicate hitting the prescribed forbidden residues at every prime dividing d. In an interval of L consecutive integers the sum of I_d is Lg(d)+O(11^ω(d)), uniformly by the Chinese remainder theorem. Use squarefree Selberg weights λ_d supported on d≤R, with λ₁=1. The sifted count is at most the sum of (Σ_d λ_d I_d(x))². Its leading quadratic form is
```
Q = Σ_(d,e) λ_d λ_e g(lcm(d,e))
  = Σ_r y_r²/h(r),   y_r=Σ_(d:r|d) λ_d g(d).
```
The equality follows from 1/g(m)=Σ_(r|m)1/h(r). Conversely, take y_r=μ(r)h(r)/G with G=Σ_(r≤R)h(r), and invert on multiples to obtain Q=1/G and λ₁=1. Inversion gives |λ_d|≤h(d)/g(d)≤2^ω(d)≤d. As 11^ω(lcm(d,e))≤lcm(d,e)≤R², the total CRT error of the squared sum is O(R^6).

Choose R=floor(L^(1/8)), and z=R^η for a sufficiently small fixed η>0. The full Euler product H=∏_(42<p≤z)(1+h(p)) has order (log z)^11 by [Mertens' estimates, stated in Lichtman, Theorem 1.1](https://arxiv.org/abs/2002.03361). Normalize its divisor weights to a probability distribution. The primes then enter a random divisor independently with probability h(p)/(1+h(p))=11/p. Its expected log is 11Σ_(p≤z)(log p)/p=O(log z), at most half of log R if η is small enough. Markov gives G≥H/2. Consequently
```
sifted count ≪ L/(log L)^11 + L^(3/4).
```
For actual centers the initial exception z+30 is also negligible. This proves both upper counts and hence both lower diameter bounds, since an interval containing k distinct centers has length at least k.

## Matching admissible patterns by averaging

Use the [CRT collar progression](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce): every candidate center has the form p=30030u+47. At primes dividing 30030 every offset in B avoids zero, whereas p−36 is a multiple of 11 and p−34 is a multiple of 13. They are composite for u≥1.

Consider candidate offsets t∈{0,…,T−1} of the center variable u. For each prime 13<p≤11k pick independently a uniform base residue u_p mod p. Retain t if all eleven values 30030(u_p+t)+47+B avoid zero modulo p for every chosen prime. For any fixed t, the survival probability is the same product over these primes. The finitely many primes through 42 change just a positive constant; thereafter all eleven residues are distinct. By Mertens the product is ≍(log k)^−11. Taking T=ceil(C k(log k)^11) for a sufficiently large fixed C, averaging produces at least k survivors for some deterministic choice of the residues. Keep any k.

The resulting joint system of linear forms, now with one common variable u, is admissible. The chosen residues certify every prime through 11k, and a larger prime cannot be exhausted by at most 11k forms. The center span is at most 30030(T−1). This gives the unconditional modular construction and the promised asymptotic upper diameter. The prime-tuples conjecture for this single finite system then gives infinitely many positive u with all required entries prime. The fixed 11- and 13-divisibilities ensure the collars are composite, so the exact A203069 criterion applies to every chosen center. This last passage, and only this passage, is conditional.
