# Actual prime endpoints impose a splitting-prime clock on affine Gilbreath tapes

The long affine-drift wheel construction has a now-complete local height/drift frontier. In particular [the smallest initial height at drift 30](https://github.com/eliottcassidy2000/math/blob/40dede8d8ebe570be823566234213c7b89c8869d/research/gilbreath-affine-drift30-global-initial-height.md) is attained by (u,v,mask)=(18,523272,23). Every finite prefix is admissible, and the [infinite-wheel construction](https://github.com/eliottcassidy2000/math/blob/168f4efe315f824f9dd6b1ee0aae8184e0b1172f/research/gilbreath-depth-six-infinite-admissible-affine-drift.md) explains why Dickson would realize every fixed prefix somewhere. That is not a common starting integer. To reconnect to actual primes, here is a bound in terms of the starting height, and an elementary high-moment exceptional-set estimate.

## 1. Exact one-way bridge to the least splitting prime

Fix positive even heights u,v, positive drift h and a length-eight mask. Let B be the first block total and s_r the sum of the first r heights, 0≤r<8. The actual endpoint at block t and phase r, for starting integer A, must be

    f_r(t) = A + 4h t² + (B−4h+rh)t + s_r.

No primality claim is needed for the identity. At a prime p not dividing 2h, its roots in t are detected by the quadratic discriminant

    Δ_r(A) = (B−4h+rh)² − 16h(A+s_r).

Suppose A>p and every endpoint in L complete blocks is prime. If L≥p, the block indices already cover all residues modulo p. Hence every Δ_r(A) is a nonzero quadratic nonresidue mod p, not merely some admissible translate. Indeed a root makes one of the endpoint values a multiple of p strictly larger than p. Positivity of the heights is sufficient; consecutivity is not required for this obstruction.

In particular take r=0, and let p_* be the smallest prime outside 2h for which Δ_0(A) is a square modulo p (including zero). Whenever A>p_*, the run has fewer than p_* complete blocks. This is an exact, individual start-specific obstruction.

For fixed tape and A→∞, Δ=Δ_0(A)<0. Use the quadratic Dirichlet character induced by (Δ/·) on modulus M=4|Δ|·2h. It is nonprincipal, and its kernel inside the units excludes all forbidden primes dividing 2h as well as primes dividing Δ. Its logarithmic conductor budget satisfies log M=log A+O_tape(1).

- **Unconditional:** [Pollack, Bounds for the first several prime character nonresidues, Theorem 1.3](https://arxiv.org/abs/1508.05035) gives primes with character value +1 below M^(1/4+ε), for arbitrary nonprincipal quadratic character mod M and large M. Therefore every actual-prime prefix of this fixed affine tape has L=O_(tape,ε)(A^(1/4+ε)) complete blocks, with an ineffective constant inherited from the small-prime-residue theorem.
- **Under Dirichlet GRH:** [Lamzouri–Li–Soundararajan, Theorem 1.4](https://arxiv.org/abs/1309.3595) applied to the index-two kernel gives a prime inside it of size at most (1+o(1))(log M)^2. Thus L≤(1+o(1))(log A)^2. In physical gaps the bound is eight times this scale, up to a final incomplete block.

A sequence of actual prime prefixes of the *same fixed tape* with L>(1+ε)(log A)^2 for a fixed ε>0 at arbitrarily large A would contradict Dirichlet GRH. There is no reverse implication and no claim that the leading Gilbreath wall must contain such a prefix. This bound measures a genuine arithmetic obstruction rather than just the drift-height wheel: one common start has a specific integer discriminant.

## 2. Effective unconditional almost-all-start block bound

For each fixed C>1 and real X sufficiently large let Y=(log X)^C. Even *without* conditioning on primality of A, the number of integers X≤A≤2X whose phase-zero endpoints are all prime throughout at least ceil(Y) complete blocks satisfies

    # exceptional A ≤ X^( C/(2C−1) + o(1) ).

In particular for any ε>0 a sufficiently large fixed C gives O(X^(1/2+ε)) exceptions. This proves a polylogarithmic maximum block length for almost every potential start in a dyadic interval, by an effective finite-character argument. It says nothing about the potentially exceptional prime starts themselves.

Proof: take primes p in (Y/2,Y] not dividing 2h and denote their number by J~Y/(2log Y). With χ_p the Legendre symbol, write

    Z(A)=Σ_p χ_p(Δ(A)).

For an exceptional A, all J symbols equal −1 so |Z(A)|=J. Use the 2m-th moment. A tuple of 2m primes with all multiplicities even contributes at most X; all such tuples are covered by (2m−1)!! J^m pairings. For any other tuple, let Q be the product of primes with odd multiplicity and E the set of primes with positive even multiplicity. Because the leading coefficient −16h is a unit at all chosen primes, the product of the odd symbols is, up to an overall sign, the primitive quadratic character mod Q at A minus a CRT-compatible root. The even symbols impose one forbidden residue at each prime in E. Expand those exclusions by inclusion–exclusion. Each term is a shifted primitive character mod Q on an arithmetic progression coprime to Q. The elementary Fourier completion bound O(√Q log(2Q)) holds uniformly in the starting point and length: the nonzero Fourier coefficients have absolute value √Q, and the geometric sums have harmonic total O(Q log Q). Thus each such prime tuple contributes in absolute value at most O(2^m Y^m log(2Y^{2m})).

Dividing the moment by J^{2m} gives

    # exceptional ≤ X(2m/J)^m + O(2^m Y^m log(2Y^{2m})).

Take m=floor(log X/((2C−1)log log X)). Since log(J/(2m))=(C−1)log log X+O(log log log X), both terms are X^(C/(2C−1)+o(1)). This uses a growing register of excluded splitting primes, not an independence hypothesis on actual primes. It only needs phase zero; using all phases gives further finite savings.

## 3. Exact actual endpoint replay for the minimum-height drift-30 tape

Take u=18, v=523272, h=30, mask23, with zero bits meaning u and one bits v, little endian. The first block sum B=2093160 and first within-block offsets are (0,523272,1046544,1569816,1569834,2093106,2093124,2093142).

Among starting primes 1000<A≤10^7, there are 664411 candidates. Requiring the first i additional prescribed endpoints to be prime gives counts:

    i=1,…,9: 115327,16357,1494,432,123,21,4,1,0.

The sole 8-gap endpoint tuple starts at 2210057. The complete phase-wheel necessary screen, with all block indices allowed modulo each prime (as required for a run at least that many blocks long), leaves 166165,27686,2744,227,13,1,0 candidates after successively reading p=5,7,11,13,17,19,23. The same screen using only phase zero empties at p=83. These imply fewer than 23 or 83 complete blocks respectively, a much weaker bound than the direct prime replay in this finite range, but independent of the size of each endpoint.

Extending the endpoint sieve to 1000<A≤10^8 gives 5761287 starting primes:

| additional endpoints i | offset | surviving starts |
|--:|--:|--:|
|1|523272|877665|
|2|1046544|109799|
|3|1569816|9089|
|4|1569834|2317|
|5|2093106|531|
|6|2093124|90|
|7|2093142|14|
|8|2093160|3|
|9|2616462|1|
|10|3139764|0|

The one start at i=9 is 63574787. This is an endpoint-primality statement, not consecutive-prime occurrence. In fact a separate direct sieve of actual consecutive primes in this range gives maximum outgoing gap 220 after 47326693, so no actual consecutive occurrence of even the first large gap 523272 exists there. The full all-wheel admissibility is unchanged.

Replay (JavaScript):
```js
const X=100000000,U=18,V=523272,h=30,b=23,N=12,off=[0];
for(let i=0;i<N;i++) off.push(off.at(-1)+(((b>>(i%8))&1)?V:U)+h*Math.floor(i/8));
const H=X+off.at(-1),C=new Uint8Array((H>>1)+1);
for(let p=3;p*p<=H;p+=2)if(!C[p>>1])
 for(let j=p*p;j<=H;j+=2*p)C[j>>1]=1;
let A=[],total=0;
for(let a=1001;a<=X;a+=2)if(!C[a>>1]){total++;if(!C[(a+off[1])>>1])A.push(a);}
let counts=[A.length];
for(let i=2;i<=N&&A.length;i++){A=A.filter(a=>!C[(a+off[i])>>1]);counts.push(A.length);}
if(total!==5761287||String(counts)!=="877665,109799,9089,2317,531,90,14,3,1,0")throw Error(counts);
```

## 4. Archive transfer

- [Hadwiger–Nelson rotation-field law](https://github.com/eliottcassidy2000/math/commit/0d4702c46b6f80cdf30f4360305d99b078a0c566) computes the imaginary quadratic rotation field Q(√−(4N−1)) from the chord geometry. The same discriminant-to-field operation is exact for the affine quadratic phase here. The famous n²+n+41 has discriminant −163; a small splitting prime can be the first prime *itself*, which explains the need for A>p in our argument. This does not identify an actual Eisenstein norm-41 gadget or all Gilbreath phases with Heegner fields.
- [Split-quadratic ground-field precision](https://github.com/eliottcassidy2000/math/commit/1b86efaf0f7e64e01d40f16d25598111d951424b) distinguishes a root in a specified finite field from a geometric root over an extension. In this proof literal roots in F_p are exactly what create composite endpoints.
- [Five-vertex tournament transfer-determinant census](https://github.com/eliottcassidy2000/math/commit/dfe44f55b0ac2910acd246328c33976238d24ce5) sees signed determinant values, including −27, rather than merely their parity. Similarly the signed discriminant is retained until its quadratic character is taken, not replaced by a size-only count.

This is a genuine number-theoretic route out of the shell parameter census: choose an actual start, then inspect its quadratic discriminant and small splitting primes. It imposes an arithmetic bound on the marked affine-drift family, not a proof of Gilbreath's conjecture.
