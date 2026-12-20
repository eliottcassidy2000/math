# The sharp five-site nonreflection threshold is two-thirds spare capacity

Let q=2h+1 be any odd base. In a shortest five-letter tie with antidiagonal ledger (s,−s), choose s>0 by global sign; thus h<s≤2h. A non-reflected word necessarily has no zero, by [the five-site contraction and saturation result](https://github.com/eliottcassidy2000/math/blob/5a00e04d477fb0c7ff1f3117e7b3f2ac66514fcb/research/euler-pascal-composite-five-site-saturation.md).

**Sharp quantitative threshold.** Every such non-reflected word satisfies

    s ≤ (4/3) h + O(1),

with an absolute constant. Conversely, the [composite factor-board family](https://github.com/eliottcassidy2000/math/blob/5dd4028aff6de2a21ac61ee05948a9931a7b2a61/research/pascal-composite-shortest-antidiagonal-five-site-families.md) contains zero-free shortest words with s/h→4/3. Hence the spare capacity D=2h−s must satisfy D≥(2/3)h−O(1), and the constant 2/3 cannot be increased. This strengthens rigidity at exact saturation to rigidity throughout the upper two thirds of the shortest-ledger band, up to an additive constant.

## A single bounded odd digit carries the correction

Write the word (a,−b,c,−d,e) with b,d>0 and a+c+e=b+d=s. The zero-trace five-cycle identity is the exact equation

    4abcde = q [c(ab+de−bd)+ae(b+d)].

If s<4h/3 there is nothing to prove. Otherwise b,d≥h/3, and at least two of the three odd digits are ≥h/6: their sum is ≥4h/3 and each is ≤h. Comparing the magnitude of the right (O(h⁴)) with the product on the left then shows the remaining odd digit has bounded absolute value, by an absolute constant. This is uniform, even if the bounded digit is negative. Consequently only two cases occur for large h: a bounded central digit, or a bounded endpoint (up to reflection). All quantities denoted O(1/h) below are uniform because b/h,d/h and the two large odd normalized digits are bounded below.

If the bounded digit is central, c=k≠0, divide by ae, normalize x=b/h,y=d/h, and use q/h=2+1/h. This gives

    1/x + 1/y = 2k + O(1/h).

Thus k≥1. If k=1 the same equation and x,y≤1 force b,d=h−O(1), so a,e=h−O(1). But the exact equation for c=1 is

    [4bd−q(b+d)]ae = q (ab+de−bd).

Its left side is negative since 4bd/(b+d)≤2h<q, and its right side is positive for these near-saturated coordinates. This excludes k=1. For k≥2 the reciprocal sum is at least 4−O(1/h). Among x,y≤1 with sum S≥4/3, the reciprocal sum is at most 1+1/(S−1), by convexity and taking an endpoint. Thus S≤4/3+O(1/h).

If the bounded digit is an endpoint, a=k≠0, let x=b/h and z=e/h. Divide the leading five-cycle terms by cd and normalize to obtain

    2k xz = z−x+O(1/h).

Indeed the terms involving the bounded a on the right contribute O(1/h) after that scaling; the remaining term is q(d e−b d)/d. For k≥1 rearrange to x=z/(1+2kz)+O(1/h)≤1/3+O(1/h) as z≤1, and s/h≤1+x. For k≤−1 similarly z=x/(1+2|k|x)+O(1/h)≤1/3+O(1/h), and s/h=c/h+z+O(1/h). This finishes the uniform bound. It is a version of the [atlas's equality-face capacity principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): keeping the named small slot exposes which term is still large enough to cancel.

## Approach the threshold

Take A odd tending to infinity, B=(A−1)/2 and k=3A−16, admissible for all A≥7 in the factor-board construction. It gives q=Ak, d=Bk, b=A(Bk+2)/(3A−4), a=d−2, c=2, e=b. These are all legal and nonzero; d/h→1 and b/h→1/3. Thus s/h→4/3. In this extremal family it is the central small slot that survives the limiting comparison. The endpoint alternative was required in the exclusion proof, not presumed away. This is the exact asymptotic capacity edge for five-digit odd formal carry ties; it is not a prime-gap assertion.
