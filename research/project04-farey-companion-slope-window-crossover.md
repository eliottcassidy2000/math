# Named Newton companions in a narrow slope window

The [Farey companion rank law](https://github.com/eliottcassidy2000/math/blob/b68a11dfb4f476f33bdbda6fbab15d9b2bf8ffcc/research/project04-named-newton-farey-companion-rank-law.md) uses all fractional tags in [0,1). Suppose the comparison also requires each fractional displacement to be at most ε, with 0<ε<1. This can happen if the displaced valuations must remain in a short prescribed interval. In the same companion-and-repetition model, the price makes a transition from g^(3/2)/√ε to order g², then to essentially the first rational denominators or to pure binary replication. Here g is the number of equal-degree named factors, and d is the common degree. All rank costs below are in units of d.

## Exact optimization rule

Keep the zero tag available. The marginal slots are powers of two from the zero tag and b·2^j from each reduced positive fraction a/b≤ε, for j≥0. Take the g cheapest with multiplicity. The original subset-sum argument works unchanged: m names in one channel need total multiplicity at least 2^m−1, binary counts attain it, and the cheapest slots automatically fill lower levels of each channel first.

Let B₀=ceil(1/ε). If g≤B₀, the only positive-tag costs needed are the first copies with a=1 and b=B₀,…,B₀+g−1, up to ties. Indeed they all cost at most 2B₀−1; a second copy costs at least 2B₀, and any a≥2 needs b≥ceil(2/ε)≥2B₀−1. Merging these first copies with the zero powers gives the exact cost
```
min_(0≤l≤g) [ 2^l−1 + (g−l)B₀ + (g−l)(g−l−1)/2 ].
```
In particular if B₀≥2^(g−1), pure binary replication already attains the minimum. This handles the exponentially narrow window without implicitly dropping the cheap zero channel.

## Wide regime: gε → ∞

Uniformly for Y≥1/ε, the count of reduced positive fractions with b≤Y and a/b≤ε is
```
(3ε/π²)Y² + O(Y log(2+εY)).
```
For a direct proof use Möbius inversion. Divisors of a,b are at most εY, and the inner sum over b/m is ε(Y/m)²/2+O(Y/m). Extending the leading sum to infinity costs O(Y), and summing the errors gives the displayed bound. If Y<1/ε no positive fraction occurs.

Sum with Y=X/2^j, and add the O(log(2X)) binary zero slots. For εX→∞ the answer is `Nε(X)=(4ε/π²)X²+O(X log(2+εX))`. The missing geometric leading tail below 1/ε is O(1/ε), absorbed by O(X). Integrate the count and invert at the g-th slot; the threshold is (π/2)√(g/ε)(1+o(1)), and εX→∞ holds exactly in this regime. The rank is
```
(π/3 + o(1)) d g^(3/2) / √ε .
```

## Critical regime: gε → λ in (0,∞)

Scale cost X=g z. In any bounded range of z, only finitely many numerators and binary levels occur, because a·2^j ≤ εX remains bounded. For fixed a and j the eligible denominators range from ceil(a/ε) through floor(X/2^j), and coprimality has density φ(a)/a with O_a(1) endpoint error. Hence
```
Nε(gz)/g → Fλ(z),
Fλ(z)= Σ_(a≥1,j≥0) (φ(a)/a) · (z/2^j−a/λ)_+ .
```
The zero tag supplies only logarithmically many such slots and vanishes after dividing by g. The sum is locally finite and continuous, strictly increasing once z>1/λ. Let zλ be the unique point with Fλ(zλ)=1. Threshold integration gives the exact leading constant at scale dg²:
```
rank/(d g²) → zλ − ∫₀^zλ Fλ(z) dz.
```
When 0<λ≤1, only numerator one and first copies enter before the threshold zλ=1+1/λ, so the coefficient is 1/λ+1/2. For larger λ the finite piecewise-linear sum records the successive appearance of other numerators and doubled slots rather than extrapolating the wide-window constant. This is a precision-versus-rank trade for the specified tagged-companion model, not a lower bound on arbitrary integral observations or a construction of an absolute shtuka.
