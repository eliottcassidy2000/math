# The total binary cubic trace guard has an exact four-generator return clock

Kaczynski, 2026-12-21. The [binary conductor comparison](./hodge-mumford-binary-conductor-marked-return-and-symmetry.md) separates total and partial ramification at the first rung. Here is an all-depth analogue of Shannon's cyclic ternary trace-guard law for total binary ramification.

Let O=Z₂[π], π³=2, t=Tr/3, K=ker t=Z₂π+Z₂π². For integers e≥2, e≤s≤2e+1 put J=2^e K+2^s Z₂. This is a nonunital subring: t(KK)=2Z₂, so the scalar contribution of a product is divisible by 2^(2e+1), and its K contribution lies in 2^eK. Then
```
O×/(1+J) ≅ C2 × C_(2^(e+1)) × C_(2^(e−1)) × C_(2^(s−2)).
```
The four named slots are torsion, the first uniformizer branch, the other uniformizer branch, and the scalar norm. A trivial slot is allowed when s=2.

## 1. Unit basis by an exact valuation staircase

Normalize v(π)=1, v(2)=3. Take g=1+π, h=1+π⁵, k=5 and −1. The valuations of g^(2^a)−1 are 1,2,4,7,10,...; after depth 3 squaring adds exactly 3. The valuation of −1−1 is 3; those of h^(2^b)−1 are 5,8,11,...; those of k^(2^c)−1 are 6,9,12,... . These lists partition the positive integers. Each U^i/U^(i+1) has two elements, hence removing the leading digit at its unique generator gives by completeness a unique product
```
(−1)^δ g^a h^b k^c,   δ∈{0,1}, a,b,c∈Z₂.
```
The product construction is an isomorphism of topological abelian groups, not merely an enumeration of residues.

## 2. Separate the scalar register with the same marked lifts

The 2-adic logarithm is defined on all principal units, with kernel the roots of unity; it is an integral isomorphism U^i→π^iO for i>3. Norms satisfy N(g)=3, N(h)=33, N(k)=125. Therefore t(log g)=log(3)/3, t(log h)=log(33)/3, t(log k)=log 5, with scalar binary valuations 2,5,2 respectively. Define
```
g0 = −g k^(−log(3)/(3 log 5)),
h0 = h k^(−log(33)/(3 log 5)).
```
The exponents are in Z₂, so these are actual integral units; their logs have zero trace. The sign in g0 also removes the norm sign. This triangular change of basis preserves the unique unit coordinates. In log g, the valuation of the n-th term is n−3v₂(n); the unique minimum is −2 at n=4. The scalar correction has valuation at least 6, so v(log g0)=−2. log h has valuation 5, and the scalar correction has valuation at least 15, hence v(log h0)=5. The two trace-zero logarithms have distinct valuations modulo three. Consequently
```
a log g0+b log h0 ∈ 2^eK
iff  2^(e+1)|a  and  2^(e−1)|b.
```
Indeed the valuation of a sum cannot cancel when its two terms occupy distinct classes mod 3. The scalar condition is exactly 2^(s−2)|c.

## 3. The guard and the return

If these three divisibilities hold, the product without its sign lies in U^6: the first branch has depth ≥3e+1, the second ≥3e+2, the scalar depth ≥3s. On U^6, log and exp preserve J, as shown next, with the endpoint using an additional diagonal trace digit. The sign −1 cannot be cancelled by the three other high-depth components. Conversely if a unit belongs to 1+J, its log lies in J and therefore the three divisibilities are necessary.

For s≤2e the scalar of x²/2 has valuation ≥2e from t(KK)=2Z₂, and all n≥3 terms have larger valuations: 2^eK contains elements of valuation ≥3e+1, and scalar parts of powers with trace zero input first gain one valuation for the second power; the bound ne−v₂(n!)≥2e for n≥3,e≥2, except n=3,e=2 gives 5≥4. So log and exp preserve J exactly. The sign −1 cannot be cancelled by elements in U^6. This proves the four slots for the interior range.

## 4. Endpoint correction s=2e+1

At this endpoint the quadratic scalar loss is governed by the normalized quadratic form Q(v)=t(v²)/2 on K. In the pure cubic basis v=aπ+bπ²,
t(v²)=4ab, so t(v²)/2=2ab is even. Thus for the *same input twice*, not two independent K vectors, the diagonal trace has one more binary digit than the mixed trace pairing. In fact t(v²) is divisible by 4. Therefore the quadratic correction is divisible by 2^(2e+1). Terms with n≥3 satisfy ne−v₂(n!)≥2e+1 for e≥2 (at n=3 this is 3e−1≥2e+1). Mixed scalar inputs are already divisible by 2^s. Hence log and exp preserve J also at the endpoint. The full formula follows.

The distinction between the mixed trace pairing and its diagonal is the same two-lattice phenomenon seen in the K4 XOR microcosm, the marked Zeckendorf carry seam, and the old dyadic Witt comparison: a quadratic square can have an extra parity digit invisible to a generic product bound. Here it is used to preserve the endpoint of an exact integral unit coordinate decomposition, not as a claim about global Hodge cycles or general arithmetic height.

## 5. Finite exact replay

The largest ideal in J is 2^eO ∩ 2^sD^(-1)=π^N O, N=max(3e,3s−2). Enumerate all units in O/π^N, using coordinate moduli 2^ceil((N−i)/3), i=0,1,2, multiplying by π³=2. Count the cosets whose 2^j-th powers fall in 1+J. Dividing the raw counts by the size of 1+J gives the following exact arrays (j begins at 0):

- e=2,s=2: 1,8,16,32
- e=2,s=3: 1,16,32,64
- e=2,s=4: 1,16,64,128
- e=2,s=5: 1,16,64,256
- e=3,s=6: 1,16,128,512,2048.

Every array equals the product of 2^min(j,d) over d=(1,e+1,e−1,s−2). In particular the maximal scalar thickness is tested separately from the interior.
