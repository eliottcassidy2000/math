# The worst two-center Hasse loss can be read from inverse binomial coefficients

In the [two-center Ferrers profile](https://github.com/eliottcassidy2000/math/blob/fee339052fbbc9fa042a56011cb23cbd89db62ed/research/witt-two-center-hasse-smith-ferrers-formula.md), let the jet lengths be h≥k, and let the center difference c have valuation v>0. After removing the h exact coordinates, the nontrivial map is T=multiplication by (c+z)^h on Z_p[z]/z^k. Write λ_min and λ_max for the endpoints of its k Smith exponents (not including the h removed axes). Both endpoints admit a one-row formula:
```
λ_min = hv − max_(0≤j<k) [jv − v_p(binomial(h,j))],
λ_max = hv + max_(0≤j<k) [jv − v_p(binomial(h+j−1,j))].
```
The second formula gives the sharp uniform precision lost in reconstruction without any Ferrers search. The middle exponents in general still require the Ferrers theorem.

The smallest Smith exponent is the least valuation of a matrix entry, preserved by integral unimodular row and column operations. Over Q_p, the inverse multiplication map has coefficients (−1)^j binomial(h+j−1,j)c^(−h−j) by the finite negative binomial expansion. Its smallest Smith exponent is the negative of the largest exponent of T. These two entry computations give the formulas.

## Exact flattening threshold

If k=1 the only exponent is hv. For k≥2 all k exponents coincide **exactly** when
```
v_p(h) ≥ max_(1≤j<k) (jv + v_p(j)).
```
Indeed their average is hv, so flattening is equivalent to every entry of T being divisible by p^(hv). Let H=v_p(h). If p^H<k, the coefficient binomial(h,p^H) is a p-unit by the first nonzero digit of h, and flatness is impossible. In the remaining case v_p(binomial(h,j))=H−v_p(j) for 1≤j<k: use binomial(h,j)= (h/j) binomial(h−1,j−1), whose second factor is a p-unit in this range. Conversely the displayed threshold implies p^H≥k, and the same valuations give flatness. The maximization can be taken over the largest j≤k−1 divisible by each p-power, rather than over all j.

More generally whenever p^H≥k, the negative binomial valuations agree with the positive ones for j<k: in binomial(h+j−1,j)=(h/j)∏_(1≤i<j)(h+i)/i every factor after h/j is a p-unit. Thus the *two extreme losses* are symmetric about hv in that regime even if the whole profile is not flat. With (p,h,k,v)=(5,25,4,1), the extremes are 24 and 26, not the large-prime prediction 22 and 28. At h=125 the corresponding profile is flat at 125. This is an arithmetic statement about the two marked scalar charts, not a gluing of the original absolute shtuka.

The same binomial divisibility data underlie the [Gilbreath prefix-cut carry spectrum](https://github.com/eliottcassidy2000/math/blob/8476c0ed728287a3e60bf852ea59670f88542225/research/riemann-gilbreath-prefix-cut-prime-power-carry-spectrum.md). There every visible coefficient prices a physical cut; here the *largest* valuation-adjusted term in the inverse prices uniform recovery.
