# Two large gaps can survive the entire cap-14 Gilbreath cone

The [253-prime cap](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md) implies that a 759-prime block with only two gaps greater than 14 has three arms of exactly 253 primes. Its half-gap row has 758 entries, with exceptional entries at zero-based positions 252 and 505. A single sufficiently large exceptional gap in a maximal two-arm block disappears by depth 256. The analogous claim for two gaps of independently varying size fails on admissible templates, even at the apex.

## The two rays

Let D take consecutive absolute differences. If a finite row is a + t v, each entry of D^d(a + t v) is eventually affine in t, with leading coefficient D^d(v) at that entry. Indeed the sign of a nonconstant affine function stabilizes, and a constant difference has zero leading coefficient. The leading coefficient is therefore computed on the zero-background row v, independently of all three arms.

For a common translation of the two gaps (v has ones at the two exceptional positions), the leading coefficients are binary and follow Pascal/XOR. At depth 511 all coefficients in row 511 of Pascal's triangle are odd. Each of the 247 windows contains both positions, so every leading coefficient vanishes. This is the *first* such row: at depth 510 the window beginning at index 0 contains both marked positions but only the even position 252 contributes. Once a full row vanishes, it stays zero.

Now put weights 17 and 11 at the two positions. Depths 511 and 512 both have coefficient alphabet {0,2,4}; the depth-757 apex has coefficient 2. These whole-row and final-cell statements have a short direct integer certificate:

```python
def cone(x,y):
    u = [0]*758
    u[252],u[505] = x,y
    out = {}
    for d in range(1,758):
        u = [abs(a-b) for a,b in zip(u,u[1:])]
        if d in (510,511,512,757):
            out[d] = set(u)
    return out

assert cone(1,1)[510] == {1}
assert cone(1,1)[511] == {0}
w = cone(17,11)
assert w[511] == w[512] == {0,2,4} and w[757] == {2}
```

Thus seams of sizes 17t+c and 11t+d give apex 2t+O(1) for any three fixed bounded arms and any fixed c,d. It is not enough to replace two large gaps by their common size or to track only their binary shadows.

## Transfer back to admissible prime runs

Take any three of the 66 admissible extremizers. For each prime p ≤ 759, choose independently a translate of each arm omitting 0. Fix relative starts by CRT; an overall phase at each prime accommodates the first arm. Make the ordinary seams 34t+C and 22t+E by putting t on multiples of the primorial and choosing the two even constants to match the selected phase differences, taking account of the diameters of the first two arms. This yields admissible 759-site templates on the stated ray: primes p>759 are automatic. For any fixed such t, assign each missing offset a distinct fresh prime larger than the diameter and use CRT to force it composite. Dickson would realize every selected fixed template as consecutive primes, with arbitrarily large half-gap apex across templates. No realization of the 759-prime shape is asserted unconditionally, and the conjecture at the wall anchored at 2 is not contradicted.

**Atlas dictionary.** The wheel-component carrier selects the exceptional sites. The homogeneous absolute-difference operator reads *direction in the space of seam heights*. Binary Rule 90 is exactly the leading response along unit-indicator directions; weighted directions need the full operator. A gap-cap theorem controls how many marked seams occur, not which direction is present.
