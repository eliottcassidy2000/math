# Six projective forms over F₅ improve the guard's small-alphabet fault frontier

Extend [the ternary frontier](https://github.com/eliottcassidy2000/math/blob/3e0535f1598adb19454061ed33ed206e20488219/research/gilbreath-248-ternary-modular-guard-all-fault-budgets.md) for verifying the actual passing combined-envelope guard. Allow a linear modular read of modulus five. The optimum fixed budget at required reference distance D is **ceil(6D/5)**, even if binary reads are also allowed. Hence the optimum adaptive budget for e wrong replies and s erasures is **ceil(6(e+1)/5)+e+s** in that menu. Mixing arbitrary moduli up to five (including 3 and 4) cannot improve this for D=1 through 5, but the mixed high-distance frontier is not claimed. Compared with the ternary bank, the first improvement is distance four: five fixed probes instead of six.

## Two quinary coordinates

Write a,b,c,d,h,f for the divided deficits at +16,+17,+40,+41,+42,+98 as in the [six-residue guard proof](https://github.com/eliottcassidy2000/math/blob/12fc27b4227dedf90da38d60351ba219e3588aa3/research/gilbreath_248_guard_modulus_six_certifies_without_exact_pins.md). Keep
```
x = a+f mod 5,
y = h mod 5.
```
A possible failure either has f=1, or has a=b=1, or has c>=5,d=5,h=6. The first two cases give x≠0 (a and f are bits); the last gives y=1. Thus (0,0) certifies the guard and its fiber need not force the original three exact heights.

Use the six projective forms x, y, x+y, x+2y, x+3y, x+4y. Every nonzero pair vanishes on exactly one, so each six-form block has distance five. To obtain residual distance r=1,…,4, append r+1 distinct directions. This realizes ceil(6D/5). Each read is a positive integer weighted interval [16,98] followed by reduction: represent zeros by 5 and each other coefficient by its positive residue. Known constants are centered away and the differences divided by four before the modular read.

## The dual six-witness bank

The isolated deep failure W=(0,0,5,5,6,0) reduces modulo five to the unit vector of h. For j=0,…,4 take satellite failures P_j with f=1, h=j and all other deficits zero, except put c=d=5 when j=2. These additional deficits do not affect the +98 failure: its two local descent cells depend on none of those sites. Therefore all six witnesses are actual failing synthetic height choices with nuisance sites frozen. Their reductions mod 5 are the six projective lines of span(e_f,e_h). Any single linear quinary read misses at least one. Modulo two, P₀ is e_f and P₂ is W+P₀, since h=2 and h=6 are both even while c,d are odd. A binary observer also misses at least one of W,P₀,P₂. Thus every permitted binary or quinary query separates at most five of these six failures. Counting D separations per failure gives the bound.

The [adaptive reference-identity proof](https://github.com/eliottcassidy2000/math/blob/a1a75faa01567b2f8b39a9854be30a9264ef47f3/research/gilbreath-248-three-flag-adaptive-all-fault-budgets.md) applies unchanged with quinary answers: to verify the reference, an adaptive tree costs b(e+1)+e+s where b is the exact fixed distance function of its probe menu. For a larger mixed menu with maximum modulus five, a D-read bank would need every row to reject every failure by itself. The six-residue lower bound forbids that. This gives b(D)≥D+1 in the larger menu, which agrees with ceil(6D/5) through D=5. In particular e=3 gives eight adaptive reads and e=4 gives ten (before erasures) even when moduli two through five can all be used. For larger distances the mixed-menu lower bound need not be sharp.

## Archive comparisons

[Simplex-cube packing and the H=21 modulus](https://github.com/eliottcassidy2000/math/commit/b6bff749b14d5e5268228f4ee3f6dd20feaceb56) is another reason to retain an obstruction after changing modulus; [inverse Smith digits in the dyadic wedge](https://github.com/eliottcassidy2000/math/commit/b2c6ef7ea5b9f3425c40ca2c3fcd0be1ee6d) separate an extra digit from extra observations; [Chebyshev equioscillation and the finite covering minimum](https://github.com/eliottcassidy2000/math/commit/d9d355f84ba46ed041d94dbb0f580626497075dc) motivate the matching primal and dual witness banks. These bounds verify the guard under the supplied envelope, not the envelope itself.
