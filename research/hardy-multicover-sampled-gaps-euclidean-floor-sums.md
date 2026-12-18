# Exact sampled gap counts without walking to the conductor

[Heraclitus’s parity rule](https://github.com/eliottcassidy2000/math/blob/172a7e49dc54e2e27aefce733ede1620dc0445c3/research/heraclitus-alternating-fibonacci-greedy-defect-and-parity-onset.md) gives the last odd and even gaps of a two-generator exact-level monoid. The same question for **any** sampling cadence has a Euclidean algorithm. It returns both the number of sampled gaps and the last one, with work polynomial in the bit length of the input, even when the transient itself is enormous. Here k≡r (mod m), 0≤r<m, and m≥1.

Define F(N;M,A,C)=Σ_{0≤j<N} floor((Aj+C)/M), with M>0. Reduce A,C by division by M and add back their affine sums. In the reduced case 0≤A,C<M, put AN+C=MY+R, 0≤R<M. If Y=0 the answer is zero; otherwise reverse the order of the horizontal rows of the floor diagram to obtain F(N;M,A,C)=F(Y;A,M,R). Indeed the row at height h contributes N−ceil((Mh−C)/A), for 1≤h≤Y, and the reversal h=Y−j gives the new floor. This takes a Euclidean number of arithmetic operations and permits negative A or C.

## Arbitrary two coprime generators

Let S=⟨a,b⟩ with coprime a,b≥2 and G=ab−a−b. In [0,G], gap k is equivalent to membership of G−k in S: write k=jb+la with 0≤j<a, then G−k=(a−1−j)b+(−1−l)a. At most one nonnegative representation exists below ab, since two different representations would differ by (b,−a) times a nonzero integer and force one coefficient to be large enough to give value ≥ab.

Put s=(G−r) mod m. Count pairs x,y≥0 with ax+by≤T and ax+by≡s mod m, for 0≤T≤G. Set g=gcd(a,m) and M=m/g. Choose y₀∈[0,g−1] satisfying by₀≡s mod g; it is unique since g divides a. Write y=y₀+gj. The allowable j run from zero to N−1, where
```
N = max(0, 1+floor((floor(T/b)−y₀)/g)).
w = (a/g)^(-1) mod M
c = w(s−b y₀)/g mod M,     v = wb mod M.
```
For modulus 1 set c=v=0. The remaining congruence is x≡c−vj mod M. Summing the number of x of that residue between zero and floor((T−b y)/a) gives
```
R(T) = F(N; aM, av−bg, T−by₀−ac) − F(N; M, v, −1−c).
```
The first floor combines the inner floor and the bound on x; the second removes x<0. Hence R(G) is the exact number of sampled gaps. If it vanishes there is no such gap. Otherwise binary-search the first T giving R(T)>0; the last sampled gap is G−T. One counting query takes O(log(aM+1)) arithmetic operations after the modular inverses, and the search takes O(log(G+1)) queries.

## Every generator in [q,q+d]

For the [shared interval verifier](https://github.com/eliottcassidy2000/math/blob/c0708e7095ddb59a780aab081a49b7ec310c0fbc/research/hardy-singleton-binary-register-interval-exact-levels.md), put J=ceil((q−1)/d). Gap band j, for 0≤j<J, is [(q+d)j+1,q(j+1)−1]. Thus the first t bands have precisely
```
H(t) = F(t; m, q, q−1−r) − F(t; m, q+d, −r)
```
sampled gaps. If H(J)>0, find the least t with H(t)=H(J), and round qt−1 down to r mod m. This is the last sampled gap. The band j=t−1 is guaranteed to contain such a gap. This approach uses two Euclidean floor sums per query and O(log(J+1)) queries; no gcd restriction on cadence.

For parity there is an explicit correction: write G=qJ−1 and L=q−1−d(J−1). For the parity of G the last gap is G. For the other parity, use G−1 if L≥2. If L=1 and J≥2, use G−q when q is odd and G−q−1 when q is even, since the preceding band has length d+1≥2. If L=1 and J=1 the other parity has no gap. For a sampled budget B(mt+e+1), use r=(e+1) mod m and discard last gaps below e+1; if the last surviving gap is K, the first permanently exact t is 1+(K−e−1)/m.

For q=131,072 and d=1, the ordinary last gap is 17,179,738,111, but the last even gap is 17,179,607,038 (a difference of q+1, not one). With cadence 65,537 and residue zero the last gap is 12,885,032,959, and there are 131,070 sampled gaps. For ⟨89,90⟩, cadence 11 and residue zero give 356 gaps with last gap 7,381. The exact reflection on lattice points is analogous to choosing the correct last layer of a modular multiplication wedge; this does not identify the two problems or add fixed Rule 30 probes.

Direct small exhaustive checks: 164,628 cadence/residue queries for 2≤a≤42, a<b≤65 with gcd(a,b)=1 and cadence up to 17; 270,810 for 2≤q≤60, 1≤d<q with the same cadences. Counts and last gaps agreed in every case. One-bit defect results interpret these as the full exceptional budgets for their stated verifier families; the counts themselves refer to exact levels.
