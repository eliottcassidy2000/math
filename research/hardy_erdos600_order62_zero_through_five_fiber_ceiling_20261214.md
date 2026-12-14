# Order 62: five-site fibers do not raise the 648-edge page-lift ceiling

On the 27-line cap-one base take arbitrary fiber sizes **0 through 5** summing to 62, and choose any legal cap-two mask within each old page's three fibers. The exact maximum remains **648**. In particular the 652-edge target left by the [unrestricted cap-one upper bound 651](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) cannot be attained with this palette. This is not an unrestricted upper bound on cap two.

## Extra penalties for maximal fibers

Use the [0–4 palette polynomial](https://github.com/eliottcassidy2000/math/blob/17c603b9384bd928b11354e82981dd4ed7591553/research/hardy_erdos600_order62_zero_through_four_fiber_ceiling_20261214.md) P=12+2(x+y+z)+xy+xz+yz, where x is fiber size minus two. With five-site fibers allowed, retain the old bonus +1 for 233. Let A,B,F count sizes zero, one, five locally. The penalty below P plus the bonus is at least both
```
  2A+B+F−3[005],
  5A+B+F−6 binom(A,2)−3[005 or 015].
```
Check this against the local upper table in the [replay](replay_hardy_erdos600_five_fiber_palette_62_ceiling_20261214.js). For smallest side zero or one the local count is a degree-two rectangle bound; for smallest side two use the [arbitrary-aspect exact formula](https://github.com/eliottcassidy2000/math/blob/b98cd6b5d900a2ddb2f08e1b23c7630b5434e743/research/hardy_erdos600_exact_two_site_fiber_cap_two_all_aspect_ratios_20261214.md). The cap-two uniform 555 upper 51 is [Lagrange's exact result](https://github.com/eliottcassidy2000/math/blob/eccc2eeacf062a1dda5cc3b8888ac168d00d1f53/research/erdos600_five_fiber_one_page_optimum_and_two_page_rigidity_20261214.md). For 335, 345, 355, 445, 455 the safe upper bounds are 28,34,39,41,47; these need not be tight. To disprove a score above U, enumerate a block containing at most floor((total slots−U−1)/3) holes, which must exist. Each other vertex specifies a rectangle in this fixed block; positive coverage and cap two on its spokes require every selected row and column of the rectangle to have degree one or two. The final rectangle multiset must cover each fixed-block edge once or twice. This finite test checks all relevant orientations.

## Only 3,896 count profiles

Let a,b,d,f count size 0,1,4,5 fibers. The counts of sizes 3 and 2 are z=8+b+2a−2d−3f and v=27−a−b−d−f−z. Let e₀ be the smaller of binom(a,2) and floor(a(a+3)/6), the spectral upper bound on the edges among empty fibers. There are at most min(e₀,5f) pages of type 005, and at most 5f of types 005 or 015 combined. This uses the unique base page for each pair and the five pages through each maximal fiber. Thus the sum of the local penalties is at least
```
 max(10a+5b+5f−3 min(e₀,5f), 25a+5b−10f−6e₀).
```
The spectral score before penalties is at most 634+d+3a+b+3f, plus a bonus at most min(45,5v,floor(z(z+3)/6)). The exact loop in the replay bounds it by 648 over all 3,896 feasible profiles. The known 648 witness uses only sizes two and three. A search for a larger graph must therefore change the base, break the old-page decomposition, or use a fiber of size at least six.
