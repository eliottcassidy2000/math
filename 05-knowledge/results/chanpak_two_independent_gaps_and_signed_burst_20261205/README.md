# Two growing gaps, independent offsets, and the remaining anchor

The [one-gap result](https://github.com/eliottcassidy2000/math/commit/17fa4f66f2e243bba4525c9ad68a55b5ca3fe167) gives the exact 23-anchored fork on a sparse family. Let H(W) count a transitive chain with one apex whose outward-comparison word is W. Define \(F(z)=H(\operatorname{bin}z)-z+(z\bmod2)\) and \(J(d)=H(\operatorname{bin}(d-1))-1\). Reversal with complement preserves H by converse.

## Exact two-gap coefficients

In \(P0^kU0^lW\), put \(X=2^k,Y=2^l\) with k,l positive, and write z for the binary value of P, u for U of length L, r for its bit reversal at width L, and d=1+val(reverse-complement(W)). The scan gives
\[
H=zd\,2^L XY-zrX+udY+F(z)+F(u)-1+J(d).
\]
The product of the two linear coefficients divided by the mixed one is \(-ur/2^L\), so scaling all three by 3/2 forces this middle invariant to scale by 3/2. A fixed nonzero middle cannot do it. Removing zeros at either end of U preserves the invariant; its now-odd factors force the target width to exceed the center width by one and the product to triple.

For \(P0^kU1^lW\), set \(p=u+1,\ b=2^L-r,\ f=\operatorname{val}(\operatorname{reverse-complement}(W))\). Then
\[
H=zf\,2^LXY+zbX+pfY+F(z)+F(f)+H(U)-2.
\]
Indeed just after U the prefix value is \(z2^L X+u\) and H is \(zbX+F(z)+H(U)-1\); the ones change the first coordinate to \((z2^L X+u+1)Y-1\) without changing H. Applying the suffix scan gives the formula. The middle invariant is now \(pb/2^L\). Normalize U to start with 1 and end with 0 by absorbing the boundary symbols into the corresponding gaps. Reverse-complementing U interchanges p,b and preserves H(U); rebalancing the exterior words can then change the constant while keeping every growth coefficient fixed.

## A literal two-gap fork and the missing 728

Take center \(u=104,L=7\), and targets \(u=188,194,L=8\). Their \((p,b)\) are \((105,117),(189,195),(195,189)\), with \(189\cdot195=3\cdot105\cdot117\).
\[
\begin{array}{c|rr|rrrr}
&z&f &[XY]&[X]&[Y]&[1]\\
0&1050&7722&1037836800&122850&810810&-2809\\
-&945&6435&1556755200&184275&1216215&-5317\\
+&975&6237&1556755200&184275&1216215&-5315
\end{array}
\]
The growth ratios are exactly 4:6:6, and the targets differ by two. Replacing the center by \(u=116,z=1170,f=6930\) keeps all growth coefficients and changes the constant from -2809 to -2205, an exact **fixed-slope offset change of 604**.

The displayed triple has heights \(2207+4m'\), \(2207+6m'\), \(2209+6m'\), where \(m'=259459200XY+61425(X/2)+405405(Y/2)-1254\). At the original parameter \(m=m'+364\), both requested targets are exact, but their required original center is 728 below the displayed center. The affine defect is \(3\cdot728=2184=3(27^2-1)\); no count-shift follows from that identity. For this growth vector the invariant forces normalized center product 12285 at width seven. The normalized center choices are exactly 104 and 116 (scan the even binary values 64 to 126), and neither gives the missing offset.

One common roster uses 11 prefix bits, k zeros, 8 middle bits, \(l-1\) ones, and 14 suffix bits. The fixed strings are:
- Center: **10000011010 | 11010001 | 10101011100001**.
- Lower: **01110110001 | 10111100 | 10011101101100**.
- Upper: **01111001111 | 11000010 | 10100010111100**.

These differ from the center in 20 and 17 literal apex comparisons respectively, independent of k,l; no cap is claimed. There are \(\Theta((\log H)^2)\) distinct constructed parameters below a height bound H: at fixed k+l the linear contribution \(B2^k+C2^l\) increases strictly on a sufficiently large half of its splits, and consecutive sums have disjoint ranges since \(A>(B+C)/2\).

## Independently growing middle: the missing +26

In the zero-zero formula let \(M=2^t-1,\ t\ge9\) and take middle values \(105M,195M,189M\) in width \(L=t+8\). Their reversals are \(234M,189M,195M\). The flank pairs \((z,d)=(35,78),(65,63),(63,65)\) give exact growth ratio 4:6:6, target difference 2, and \(2H_- -3H_0=3\). The current anchor is -3, so adding 26 to **each** endpoint would give the original anchor 23.

For the reversal identity, write \(a(2^t-1)\) as the 8-bit prefix a−1, then \(t-8\) ones, then the complement of that 8-bit prefix. Reversing gives \((256-\operatorname{rev}_8(a-1))M\). The middle constants F(u)−1 are \(-24570\cdot2^{t-8}+194\) at the center and \(-36855\cdot2^{t-8}+290\) for both targets. The scan is affine in \(2^{t-8}\) because an all-one run does not change H, so t=9,10 certify the two coefficients. The other flank contributions are -1,1,3 respectively. The sample \(t=9,k=l=2\) gives \(5\,725\,176\,013\to 8\,587\,764\,021, 8\,587\,764\,023\). No common +26 move has been established. A finite check of one fixed chain reversal, two reversals sharing a fixed chain endpoint, and a chain reversal paired with one apex flip found no nonzero offset change in the small tested ranges that survived all sample parameter settings. This is not a global obstruction.

## Each original-anchor lane separately, with two actual gaps

The earlier [central two-flank formula](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/a002061_minimal_tournaments_20261203/PAIRED.md) for dyadic addresses is \(K+Zxy+Bx+Cy\). An exhaustive core-order-through-eight profile scan, allowing independent power-of-two shifts of the two addresses, gave both original-anchor lanes separately:

| branch | center polynomial | target polynomial |
|---|---|---|
| upper | \(2608XY+2118X+888Y+779\) | \(3912XY+3177X+1332Y+1159\) |
| lower | \(6144XY+1770X+2616Y+819\) | \(9216XY+2655X+3924Y+1217\) |

For upper use center rows (2,12,17,37,43,71,159,63), apex win mask 68, target rows (4,5,56,19,99,203,143,31), mask 136, both addresses (X,Y). For lower use center (18,36,65,7,46,77,27,127), mask 183, addresses (2X,Y); target (2,12,25,113,195,23,167,47), mask 30, addresses (X,2Y). The fixed panels differ by 13 or 18 flips respectively; lower also moves a flank vertex by one deletion and one addition. These two center polynomials cannot agree when both left exponents are at least three: lower is 3 mod 16 while upper is 11 mod 16. The scan found no simultaneous 23-anchored triple in this exact profile form.

## The 3→5 analogy and the two Collatz tests

The [earlier fixed-center split](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fixed_center_fractal_hyperelliptic_20261130/README.md) keeps one mark and doubles each of two flanks. Here the useful correspondence is one full address and two separate tests on each signed branch, not a geometric conjugacy.

For fixed \(\epsilon\), write \(x+\epsilon=2^s u\) with u odd. The first \(s-1\) accelerated steps rise, and the next ends at \(y=(3^su-\epsilon)/2^b\), where \(b=v_2(3^su-\epsilon)\). Given y prime to 3 and a desired s, **legality** is \(2^b y\equiv-\epsilon\bmod3^s\), one class of b modulo \(2\cdot3^{s-1}\). On that class set \(u=(2^by+\epsilon)/3^s\). The **retreat** threshold is \(2^{s+b}>3^s\), with a possible tie on plus. Indeed \(2^b(x-y)=Du-\epsilon(2^b-1)\) and \(Du\equiv-\epsilon\bmod2^b\), where \(D=2^{s+b}-3^s\). A further legal period in b forces strict retreat. This constructs backward certificates for arbitrarily long initial rising runs; it does not force a fixed forward address into the correct part of its class.

With \(B_s=\lceil s\log_2(3/2)\rceil\), the successful first-burst starts form one odd residue class modulo \(2^{s+B_s}\) per s up to at most one possible plus equality per s. For \(b>B_s\) one has \(D>2^b\), ruling out equality. Their density among odd starts is \(\sum_{s\ge1}2^{1-s-B_s}=0.713725497675891\ldots\) on each sign, with counting discrepancy \(O(\log X)\) through X. The congruence and the magnitude test can therefore be handled separately backward, while a forward fixed sign cannot freely choose the exit exponent.
