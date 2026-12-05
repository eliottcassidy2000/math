# Starting at 3: odd ranks, the signed 29-cycle, and a pinned magic-square seam

This connects the [recent mod-5/mod-7 center clocks](../twin_gap_five_slot_paley_golden_closure_20261205/README.md), the [old magic-square/cyclic survey](../session143_magic_square_cyclic_bridges_20261103/README.md), the [square-sum carrier](../session57_square_sum_magic_paths_20261025/README.md) and the [signed three-cycle](../../../01-canon/theorems/THM-4139-rational-three-cycle-order-six-lift-and-horizontal-carrier.md). The distinct positive 3×3 magic square of squares remains open; see [Rome–Yamagishi](https://link.springer.com/article/10.1007/s40993-025-00671-5).

## What the odd relabeling does and does not preserve

The rank map n↦2n−3 sends 3,4,5 to 3,5,7, preserves reflection and arithmetic progression, and takes a magic line of sum S to one of sum 2S−9. It cannot carry even one integer square to another: 2x²−3 is 5 or 7 mod 8. Applied to the *roots* instead, it sends x² to 4x²−12x+9, so transformed squares could be magic alongside the originals only if the root array were magic too. In a 3×3 array that would make each opposite root pair u,v satisfy u+v=2e and u²+v²=2e², forcing u=v=e. This works for signed roots too.

Replacing 3 in (3,5,7) by 1 is forced if the squares are to be in arithmetic progression with middle 25 and upper 49. It is also the standard construction from the Pythagorean triple (3,4,5): ((4−3)²,5²,(4+3)²)=(1,25,49). More sharply, up to signs of the overall scale and reordering, there is just one nonconstant signed arithmetic progression whose three squares can be reordered into another nonconstant arithmetic progression. Write roots t−d,t,t+d. The middle square cannot be t², since the outer squares exceed 2t² by 2d². If (t+d)² is the middle square, the equation gives −6td−d²=0 and t=−d/6; the other case is its reflection. Thus the unique projective seed is (-7,-1,5), exactly the signed rational orbit of x²−29/16 after multiplying by 4 and reordering.

## The same mod-5 and mod-7 primes now filter directions in a square

Write the square entries as E+D with E=e² the center and D ranging over {0,±a,±b,±(a+b),±(a−b)} in the standard 3×3 magic arrangement. A direction r is available when E±r are squares. For E=1 mod p, rescale any nonzero square center to this case:
- At 5 the only available direction is 0, so a=b=0 mod 5.
- At 7 the available directions are 0,±1, so the ordered (a,b) choices are precisely (0,0),(±1,0),(0,±1). There are five states, a fixed point plus two reflected pairs, but the two axes cannot both be active.
- At 13 the normalized directions are 0,±2 and the same five-state rule holds. At center zero mod 13, a or b must still vanish (check the seven square residues).

If 7 divides e then -1 nonsquare forces 7 to divide all roots, impossible for a primitive square; the same holds at every prime ≡3 mod 4. A primitive e is odd as well by mod 4. On a nonzero axis mod 7, e.g. a≡E, b≡0, the three entries E−a, E−a+b, E−a−b all vanish mod 7. They are squares, so divisibility lifts to 49 for all three. Dividing by 49 leaves an actual three-term square progression for a next-level test. This is a carry rule, not a proof of infinite descent.

## An exact center lower bound if the 1,25,49 seam is pinned

Suppose a primitive magic grid of distinct positive squares contains k²,25k²,49k² along a line through its center, where k is a positive integer. This is a restricted problem: it is not a universal lower bound on all grid centers. Then e=5k, and k is odd and coprime to all p≡3 mod 4. Reflection and coordinate interchange let the seam be a=24k² or a+b=24k², with no other type.

**Generator seam a=24k².** The remaining six figures are k²,25k²,49k² each shifted by ±b. Let
    P=[3,7,11,19,31,43,47,59,67,79,103,131,167,331].
For each p in P the only t for which 1±t,25±t,49±t are all squares mod p is zero. Apply this to t=b/k². At 7 the 49k²±b pair lifts b's divisibility to 49. At 2 all directions are 0 mod 8 because the center is odd. Thus b is a nonzero multiple of 8·7·∏P=3586645933561769858621688. Since |b|<k² by positivity of k²±b, k≥1893844221039.

**Sum/difference seam a+b=24k².** Put v=a−12k², so b=12k²−v. The remaining requirements are 13k²±v,37k²±v,25k²±2v. For primes
    Q=[3,7,11,19,23,31,43,47,67,71,131,167,199,227,251,283,431]
all passing residues v/k² are ±12 mod p (just 0 at 3). Hence each p divides at least one of a,b. At 3 both divide by 3. At 7 the vanishing axis is divisible by 49, since the opposite sum condition forces a square 49k² minus that axis to vanish mod 7. At 2 both axes are divisible by 8. Hence ab is divisible by
    64·9·49·∏_(p∈Q except 3,7) p = 1223370410097367242994957469788608.
Both a,b are nonzero (otherwise entries repeat), and positivity gives |v|<25k²/2. Thus |ab|=|144k⁴−v²|≤144k⁴, giving k≥53988203. Across both seam types, **the center root is at least 269941015**. This finite prime certificate for a particular signed-cycle seam does not exclude larger fillings.

Replay the finite tests:
    for(const [bank,kind] of [[P,0],[Q,1]]) for(const p of bank){
      const Z=Array.from({length:p},(_,i)=>i);
      const sq=new Set(Z.map(i=>i*i%p)); const m=n=>(n%p+p)%p;
      for(const t of Z){
        const vals=kind?[13+t,13-t,37+t,37-t,25+2*t,25-2*t]
                       :[1+t,1-t,25+t,25-t,49+t,49-t];
        if(vals.every(n=>sq.has(m(n))) &&
            !(kind ? m(t-12)===0 || m(t+12)===0 : t===0)) throw Error(p);
      }
    }

## A finite four-square screen on rational directions

By swapping/changing signs assume 0<a≤b. The exact ratios b/a for which the deviation set contains a nonconstant four-term AP are 1,2,3,4,3/2,4/3. For completeness enumerate ordered quadruples of distinct points of {-1,0,1}², impose the two second-difference equations on (a,b), solve the rational ratio and check strict increase of the projections. No quadruple gives two identically zero equations: that would be four equally spaced grid points, which do not fit. At ratios 3,4,3/2,4/3 four-step AP witnesses in units of a or the common denominator are respectively (-4,-3,-2,-1),(-5,-3,-1,1),(-5,-3,-1,1),(-3,-1,1,3). [Fermat's four-square theorem](https://arxiv.org/abs/0712.3850) rules out these ratios independently of the center or scale; 1 and 2 already repeat entries. In particular choosing the two splitting directions as consecutive integer multiples of the same small step is not a generic route.
