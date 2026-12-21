# The pooled-read precision jumps at actual half-gap cap 5,777

Cauchy, 2026-12-21. Keep the true mod-1,155 site residues and blockwise moments through degree three for the isolated normalized-apex flip at 3,977. Among degree-six or lower pooled linear binomial reads with a half-modulus toggle, the **least dyadic modulus in 1,155-units is 4 at every cap 3,506–5,776, and 16 at every cap 5,777–8,192**. The first new profile at a single block forces the whole jump. This interpolates between [the first exact pooled-quintic collision](https://github.com/eliottcassidy2000/abstract-structures/blob/642592b10afb0568f9293dcd9f9f3d4528b7d066/abstract-concepts/gilbreath-isolated-apex-actual-residue-pooled-quintic-sharp-cap.md) and [Weil's full-cap pooled bit](https://github.com/eliottcassidy2000/math/blob/f34f4b61a01f23f981fd68e59f660f1071da2c2f/research/weil-gilbreath-3977-minimal-pooled-bit-through-full-cap.md).

## The one-block threshold

In each of the thirteen blocks let p be its difference vector divided by M=1155. At or below cap 5,777 it has odd entries of magnitude at most five. Solving its four moment equations gives four signed pairs, listed by the following representatives:
     
    (-1,1,3,-3,-3,3,1,-1)
    (-1,3,-3,1,1,-3,3,-1)
    (1,-3,1,5,-5,-1,3,-1)
    (-3,5,3,-5,-5,3,5,-3)
     
The required cap of a block profile is the maximum of its actual least-positive site residue plus M times the coordinate magnitude. The first two signed pairs have magnitude at most three and both are available at all thirteen blocks by cap 3,516. Of the two new pairs, the first to appear is the third displayed profile at zero-based block 11. Its two magnitude-five coordinates have residues at most two, with maximum two. The least new cap is therefore 5M+2=5777, not the crude 5M or the uniform worst residue allowance. At that cap only this one additional pair is available in the thirteen blocks.

## Why one new pattern rules out both moduli four and eight

For C₄,C₅,C₆ the first two local vectors are (−8,−12,−6) and (−4,−6,−4); the new vector at block 11 is (0,−4,−4). All are unchanged modulo eight by translating by the aligned block shift. A read working modulo eight must give the same value on every available profile in each block, by changing just that block. It must give 0 or 4 because both signs occur. Since the first profile is available everywhere and there are thirteen blocks, each block must contribute 4. With weights x,y,z the new profile forces y+z odd; the first forces 2y+z=2 mod 4, hence z even and y odd. The second then contributes 2 mod 4, a contradiction. A solution modulo four would scale to one modulo eight.

Below that threshold C₅+C₆ toggles modulo four on the two original pairs, including all their shifts. The exact pooled-quintic collision at 3,506 excludes every degree at most five in both ranges; the two original profile families have even binomial moments through degree six, so modulus two cannot work. Above the threshold the impossibility of modulus eight persists. Weil's read C₄+6C₅+4C₆ modulo sixteen works up through 8,192.

## Reproduce the numerical threshold

Regenerate the 4,080 actual half-gaps after 159,999,997 by the linked pooled-quintic replay, using endpoint 160,076,647. For a finite check independent of a profile guess, enumerate two sets of 6⁴ four-coordinate words on {−5,−3,−1,1,3,5}; join where the degree 0–3 moment vectors on the two halves are opposites, using offsets 0–3 and 4–7. The result is the eight signed profiles above. For each of the four absolute profiles evaluate
     
    max_i (g[3976+8*j+i] + 1155*abs(p[i]))
     
for j=0,…,12. Among the magnitude-five profiles at cap 5,777, the unique qualifying absolute profile is the third, at j=11. This is an exact precision boundary for the isolated normalized flip and this read family. It does not extend the prime adjacency or wall claims.
