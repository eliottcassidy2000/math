# Project 07: exact savings from a power-to-linear substitution

Let p be odd, s≥2 prime to p, and k=sm. In the split conjugate chart prescribe b,b' with pole depths se,e respectively, e≥1; assume v(k)≥se, so the required marked input coefficients rho=−kb and rho'=−kb' are integral. With c=1 there is an integral polynomial G with the required leading term (UV)^k and marked coefficients whose normalized polynomial has exact denominator exponent

    E = k·se + m(s−1)e = k(se+e) − ke/s.

This gives savings linear in k below the lower edge k(d+e) of [Euler's upper interval](https://github.com/eliottcassidy2000/absolute-shtuka/blob/41d07b28f4143b950bc110aed547cdf73ee00a99/sources/project07-two-pole-upper-interval-fixed-normalization.md). It generalizes the idea behind [specific two-pole cancellations](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ba1060c3dd6dec93e6673817f21cb15cb1226366/sources/project07-split-shift-sharp-nine-digit-floor.md) but does not classify the minimum for all k and depths.

Put gamma=b'^s/b, a unit, and Q=V^s−gamma U. Use the local model

    G = U^k Q^m + rho U^(k−1) Q^m + rho' U^k V^(s−1) Q^(m−1).

Replacing V^s by U strictly lowers total degree; the indicated leading term is the only degree-2k term. The two marked coefficients are rho and rho'. For the potentially relevant degree-2k−1 correction when s=2, a replacement in the first term has exponent pair (k+1,k−2), not either marked pair. Thus the normalizing shift is indeed the one prescribed.

Under the shift, Q becomes (V+b')^s−b'^s−gamma U. Its coefficient loss is exactly (s−1)e, with linear V coefficient q1=s b'^(s−1). Thus all terms of the shifted G have loss at most E by the binomial theorem. Setting U=0 and taking the coefficient of V^m provides equality. Relative to b^k q1^m, its value is

    1 − k − k(s−1)(m+1)/(2s).

Indeed, the first two terms contribute 1−k. For the third term only the constant and linear terms of (V+b')^(s−1) and the linear and quadratic coefficients q1, q2 of the shifted Q can contribute. Using q2/q1=(s−1)/(2b') gives the last summand. The displayed factor is a unit, since p divides k and is coprime to 2s. Accordingly this marked Taylor coefficient witnesses exactly E.

## Realizing the same equation at both split faces

In K=Q(sqrt(2)) use p=7 at the root sqrt(2)≡3, k=s·7^(se) with 7 not dividing s, and rho=(3+sqrt(2))^((s−1)e). Its conjugate has valuation (s−1)e and rho is a unit. Consequently b=−rho/k, b'=−conjugate(rho)/k have the prescribed depths. Keep the two marked coefficients exactly. For every remaining coefficient pair use the Chinese remainder theorem to approximate the local model at this face, assigning it the conjugate-swapped approximation at the other face; for a diagonal coefficient use a rational integer (the split completion is Q_7). For example approximation precision 2k·se+1 in the original chart guarantees shifted errors are integral of positive valuation. The resulting integral global polynomial has conjugation-swap symmetry and preserves the witnessed E at both faces. The underlying rational chart is available because the two slopes differ by a 7-unit.

The transfers are a normal-form subtraction (one power block becomes one linear coordinate), a CRT two-face lift, and the marked Taylor read rather than the constant receipt. They price an explicit local comparison and do not construct an absolute shtuka.
