# Exact inverse-branch ambiguity of shifted Pollock summand reads

Let \(T(x)=(x^3-x)/6\) and \(O(x)=(2x^3+x)/3\) be the centered tetrahedral and octahedral polynomials. **Proved:** a common-target inverse ambiguity for either polynomial at 3 is controlled by one arithmetic ball: in the two-read setup \((F(x),F(x+h))\) modulo \(3^k\), with \(s=v_3(h)\) and \(k>s\), a fraction exactly \(3^{-(k-s-1)}\) of targets leaves two branches tied, and every other target separates all three. The mask of tied targets is precisely \(F(h)\bmod 3^{k-s-1}\). Two extra marked shifts \(h,2h\) separate every target iff \(k>2s\), the sharp threshold if all permissible shifts are divisible by \(3^s\). There is an analogous exact dyadic table below. These are branch recovery statements for individual marked figurate values, not a representation theorem or a claim about the higher-order simultaneous Pollock chart.

The question is prompted by the [mixed sextuple discussion](https://github.com/eliottcassidy2000/math/commit/de6891770a0a0d4aa01cfaa4414415dec06e2cf5): which local ambiguity is truly present in the cubic summand, and what does it cost to remove it by retaining another mark?

## A single complementary root controls a disagreement

For \(F(x)=A x^3+B x\) over characteristic zero, if \(F(x)=F(y)=t\) with \(x\ne y\), the third root of \(F(X)-t\) is \(z=-x-y\). Subtract the shifted reads:
\[
 F(x+h)-F(y+h)=3A(x-y)h(h-z).
\]
Thus one complementary branch determines the loss of precision when trying to tell the *other two* apart. Here \(3A=1/2\) for \(T\), and \(3A=2\) for \(O\).

## Exact ternary ambiguity, and the price of a universal repair

On each of the three residue discs \(x=r+3u\), \(F\) is an isometric bijection in \(u\) onto \(\mathbb Z_3\). In fact when \(x,y\) lie in the same disc, the factored difference of their numerators has a second factor that is a unit mod 3: it is \(x^2+xy+y^2-1\equiv-1\) for \(T\), and \(2(x^2+xy+y^2)+1\equiv1\) for \(O\). Dividing by 3 makes the difference have valuation \(v_3(u-u')\). Finite bijectivity on every digit grid and completeness give the inverse. Both polynomials are integral on the three discs. At \(t\bmod 3^k\) the branches are therefore represented by three specific residues modulo \(3^{k+1}\), and each shifted read is well defined at that precision.

Take exact inverse points above any lift of \(t\). Two distinct branches differ by a unit, so their shifted read difference has valuation \(s+v_3(h-z)\), where \(z\) is the third branch. If \(k\le s\), all three collide. If \(k>s\), only the complementary branch \(z\equiv h\bmod3\) can give a collision, and it does so iff \(z\equiv h\bmod3^{k-s}\). By the disc isometry this is iff \(t\equiv F(h)\bmod3^{k-s-1}\). That gives the stated exact frequency among uniformly chosen target residues, independently of the lift.

With both shifts \(h,2h\), a persistent ambiguous pair would require the same complementary root \(z\) to agree with both modulo \(3^{k-s}\), impossible if \(k>2s\). Conversely, if all permitted shifts are multiples of \(3^s\) and \(k\le2s\), at target \(t=F(0)=0\) the pair complementary to \(z=0\) fails every such marked read: each difference has valuation at least \(2s\). No single nonzero shifted read succeeds uniformly at any precision, because target \(t=F(h)\) makes its complementary pair agree even exactly. This distinguishes a rare ambiguity from a removable worst-case ambiguity.

## Exact dyadic table for tetrahedral reads at even lags

The octahedral polynomial alone is an isometric bijection of \(\mathbb Z_2\), since \(2(x^2+xy+y^2)+1\) is odd in its divided difference. For \(T\), the even disc \(x=2u\) maps isometrically in \(u\) onto \(\mathbb Z_2\). Each of the odd discs \(x=\pm1+4u\) maps isometrically in \(u\) onto \(4\mathbb Z_2\) after dividing its output by 4. Indeed its bracket \(x^2+xy+y^2-1\) for \(x,y\) within the same odd disc is 2 modulo 4, and the image is divisible by four from \((x-1)x(x+1)/6\). Thus for \(k\ge2\), targets not divisible by four have just one branch, while targets in \(4\mathbb Z/2^k\mathbb Z\) have an even branch \(e\) and two odd branches. For even \(h\), shifting preserves the needed precision within each disc.

Write \(s=v_2(h)\ge1\). An even–odd pair has valuation \(s-1\) in the shifted read difference, since its complement is odd and the difference of its input branches is odd. The odd–odd pair instead has valuation \(s+v_2(h-e)\), since its branches differ by exactly 2 mod 4. For \(t\in4\mathbb Z_2\), the even inverse \(e\) ranges through \(8\mathbb Z_2\) and \(v_2(e)=v_2(t)+1\). Hence, conditional on a target divisible by four:

- If \(k\le s-1\), all three branches tie.
- If \(k\ge s\) and \(s=1\) or 2, the even branch is distinguished, and the odd pair tie exactly when \(k\le2s\).
- If \(k\ge s\) and \(s\ge3\), only the odd pair can tie. It ties for fraction \(2^{-\max(k-s-3,0)}\) of the targets divisible by four. Equivalently the tie is \(t\equiv T(h)\bmod 2^{\max(2,k-s-1)}\), using the isometry of the even branch.

In particular a single lag of valuation one gives uniform dyadic branch recovery at \(k\ge3\), in contrast with every fixed single ternary lag.

**Audit.** Over 225 polynomial/prime/precision/lag combinations, compared the exact branch counts for 59,022 ternary and 22,484 dyadic target residues, and checked the repaired ternary read on all 47,568 targets in the tested parameter range \(k>2v_3(h)\).
