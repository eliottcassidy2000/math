# Sharp Frobenius stopping precision for every elementary binary cube

Generalize [Euler's exact Klein and eight-cube stops](https://github.com/eliottcassidy2000/abstract-structures/blob/9a96a638b624ac4029c4a0786cbbdbfb2c49491d/cards/marked-ray-escape/rule90-klein-and-cube-sharp-filtered-recognition.md) and his [sixteen-cube certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/345bce677a5d8990dedf8133f3a7118a77bb36e9/cards/marked-ray-escape/rule90-sixteen-cube-certified-filtered-stop.md) to all ranks, without enumerating binary layers. This is the zero-augmentation branch of the exact abelian clock comparison, not a bound on prime gaps.

Let H=C2^t for t≥1, let O be any unramified 2-adic integer ring, and let sigma square group elements and act by coefficient Frobenius. For a retained integral U of zero augmentation **mod 2**, the least comparison precision r that always forces U≡0 mod 2^b from sigma(U)≡U² mod 2^r is
```
 R(t,b) = 2(b−1) + max(t,2t−3) + 1.
```
In particular for the seed the thresholds are 2,3,4,6,8,10,… at ranks t=1,2,3,4,5,6,… . For t≥4 every longest false lift has, after dividing by its lowest coefficient power, **one constant nonzero digit** on the entire cube. This rigidity and the sharp bound hold over unramified coefficient extensions as well as over Z_2.

## One transform, three valuation regimes

For an approximate solution the augmentation α is zero mod 2^r by scalar digit induction. Subtract α times the identity to make augmentation exactly zero without changing the equation or the tested digits (R(t,b)≥b). In an elementary binary group sigma of this adjusted input is now zero. It suffices to compute the maximal coefficient valuation of X² when X is primitive and its augmentation is exactly zero; scaling X by 2^k adds exactly 2k to that valuation.

Let W be unnormalized Walsh transform so W²=2^t I. The multiplicative spectrum λ=W X satisfies λ_0=0. Let s be the minimum valuation of its entries; necessarily 0≤s≤t, since X is primitive. Put B=2^(-s)λ. It has at least one unit entry, B_0=0, and
```
 min v_2(W B) = t−s,
 v_2(X²) = 2s−t + min v_2(W(B²)),
```
where the B² inside W is entrywise, and valuation of a group-ring element means minimum coefficient valuation. There are three cases:

* **s=t.** W B is nonzero modulo 2 in at least one coordinate. All signs reduce to 1, so the corresponding value of W(B²) is the square of that nonzero residue. Thus v_2(X²)=t.
* **s≤t−2.** The forward transform cannot lower coefficient valuation, and the minimum valuation of (W X)² is exactly 2s, so v_2(X²)≤2t−4.
* **s=t−1.** If W(B²) were all divisible by 2^t, then Y=2^(−t)W(B²) would be integral with zero augmentation. Every character value of such an integral Y is even: its signs all reduce to 1, so it reduces to the augmentation. But W Y=B² has a unit entry. Contradiction. Hence v_2(X²)≤2t−3.

This proves the upper bound. For the rigidity, at t≥4 the last regime is the only way to attain 2t−3. Here X=W B/2; writing χ(h) for the binary sign exponent, its digit relative to X at the identity is −Σ_(χ(h)=1) B_χ mod 2. Equality requires W(B²) to be divisible by 2^(t−1), hence by 4. Subtract its value at the identity from its value at h and divide by 2. The resulting sum of B_χ² over χ(h)=1 vanishes mod 2, so its square root Σ B_χ does also in the residue field. Thus every X_h has the same nonzero residue. In fact, for a nonconstant normalized seed in this regime, W(B²) has valuation at most 1, so v_2(X²)≤t−1; the other regimes then give overall v_2(X²)≤max(t,2t−4) on nonconstant seeds.

## Extremizers

For every t the integral zero-augmentation vector S−2^t·1, S=Σ_(h∈H)h, has primitive coefficients and square of valuation t. For t≥3 take a coset C of a hyperplane of the **dual** cube missing the trivial character. Let B be its indicator with a single +1 changed to −1. Walsh transform of the unflipped indicator is supported on two points and attains valuations t−1 there. The flip subtracts 2 times a character column, so W B has all entries of valuation 1. Thus X=W B/2 is integral, primitive and of zero augmentation because B_0=0. Its spectrum is 2^(t−1)B and B² is the unflipped indicator, so v_2(X²)=2t−3 exactly. Scale by 2^(b−1) and choose the larger of the two valuations to get a retained counterexample one digit below R(t,b). Neither construction needs a search over potential second-layer lifts.

Checked both extremizers in ranks 1–9 (the coset extremizer in ranks 3–9) and the inequality on 900 seeded integral zero-augmentation inputs using exact integer Walsh convolution. The separation is between finite shapes and their next retained bits. This is not a global integral lift, an absolute shtuka, or a Gilbreath proof.
