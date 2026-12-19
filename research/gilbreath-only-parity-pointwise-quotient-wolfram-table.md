# Parity is the only nontrivial pointwise quotient of absolute difference

This complements the [all-rule Gilbreath parity census](https://github.com/eliottcassidy2000/math/blob/185fd7ff46ac33da9631cbb432416bbe3dd88170/research/wolfram-all-rules-exact-gilbreath-difference-quotients.md). It says which information *can* be compressed, and then gives a minimal local repair when more colors are needed.

Suppose a coloring φ of the nonnegative integers has any deterministic comparison table G such that φ(|a−b|)=G(φ(a),φ(b)) for every a,b. Then φ is injective, constant, or parity up to a relabeling. In particular even allowing arbitrarily many colors does not create a new nontrivial pointwise quotient.

**Proof.** If two distinct values have the same color, their positive difference has the color of zero by using the same second input. Let d be the least positive integer with φ(d)=φ(0). Comparing a≥d against d or 0 gives φ(a−d)=φ(a). So the coloring is periodic mod d, and no two different residues can share a color, because their difference would be an earlier positive member of the zero class. Now compare the input pairs (d+1,0) and (1,d) for d≥2. Their colors agree componentwise, so 1 and d−1 must have the same color. That forces d=2. Both d=1 and d=2 give valid tables.

**Minimal repair for more colors.** Given residues a,b modulo M, retain the order comparison a≥b only when 2(a−b) is not 0 mod M. That is exactly when the two possible signed residue differences are distinct. Either order occurs for each marked pair of residues by lifting one entry sufficiently far, so on such a pair the one additional bit really is necessary. In a Gilbreath triangle this cleanly separates the parity register that propagates by Rule 90 from comparison bits that can change the modulo-M amplitude. The comparison bits must come from the actual integer triangle, not be chosen independently.

## The exact induced Wolfram rules through the surviving parity quotient

For elementary truth tables with constant complement derivative, write f(L,C,R)=aL+g(L+C,C+R) over F2, with g(x,y)=A+Bx+Cy+Exy. The first-difference output rule is
```
(a+B)L+(B+C)Cen+C R+E Cen(L+R),
```
where Cen denotes the center input and the scalar C is the y-coefficient of g. Output complement changes A only. There are exactly 16 induced rules, eight linear and eight with the genuinely nonlinear term Cen(L+R). The latter do not themselves descend through another difference (their complement derivative contains L+R). This is a structural explanation of the 32→16 cutoff, not a numerical similarity between rule labels.

Truth table replay (rule, output complement, induced rule):
```
0, 255, 0
15, 240, 240
23, 232, 132
24, 231, 116
36, 219, 72
43, 212, 184
51, 204, 204
60, 195, 60
66, 189, 46
77, 178, 222
85, 170, 170
90, 165, 90
102, 153, 102
105, 150, 150
113, 142, 226
126, 129, 18
```
Neither statement settles the prime-2 wall or the single-seed Rule 30 prize problems.
