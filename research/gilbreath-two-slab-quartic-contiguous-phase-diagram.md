# The quartic interval loses resonance a full power earlier than the diameter

For two length-L slabs separated by D, keep both quotas and joint moments through grade three fixed. Let I₄ be the largest **span of consecutive** fourth-binomial values in any such fiber, using distinct slots. Then:
```
L ≪ D ≪ L²:   I₄ = (1/192 + o(1)) D² L³,
L² ≪ D ≪ L⁵:  I₄ = (1/384 + o(1)) D L⁴,
D ≫ L⁵:       I₄ = Θ(L⁵).
```
The transition windows comparable to L² and L⁵ are not asserted here. Compare the [quartic diameter constants](https://github.com/eliottcassidy2000/math/blob/f3af6882f5ef404d7e019be9da05b85fb48e4c71/research/gilbreath-two-slab-quartic-sharp-leading-constants.md): the diameter has its first cutoff at L³, whereas the *filled interval* already loses the resonance at L². Everything concerns frozen subsets.

## Why the pitch partitions the interval before it partitions the diameter

Use [Littlewood's exact elimination](https://github.com/eliottcassidy2000/math/blob/7509a43dcec06066f8bdd04c322fdaa30fab435b/research/gilbreath-two-slab-quartic-resonance-integral-cutoff.md) in local binomial moments. For changes a,b within a common lower-moment fiber,
```
ΔM₄ = a₄+b₄ + ((D+1)b₃−(D−1)a₃)/2 − D(D²−1)b₁/12.
```
Partition the fiber by the right slab's integral local first moment. Consecutive levels have centers separated by D(D²−1)/12, up to an error band of width O(D L⁴+L⁵). Therefore when D≫L² distinct levels are separated by gaps, even when the levels themselves are all present. Within one level, both local first moments are fixed. The exact centered elimination then reduces the dominant term to D(b₃^cent−a₃^cent)/12. The sharp one-slab centered cubic bound at fixed first is L⁴/64+O(L³) in power moments, by subtracting L²u/8 from u³. Hence within any first-moment level the span is at most (1/384+o(1)) D L⁴.

If D≫L⁵, the same lower-moment equations force b₁=0 and b₂=0 for every change: use the local quadratic and cubic bounds in order. The remaining quartic variation is a₄+b₄+D b₃. Its integer b₃ pitch is D, while the residual window is O(L⁵). No contiguous interval can cross that pitch. An in-slab native grade-four bank yields Θ(L⁵), so this ceiling is sharp in order.

## The linear interval in the intermediate regime

The [sharp local cubic construction](https://github.com/eliottcassidy2000/math/blob/f3af6882f5ef404d7e019be9da05b85fb48e4c71/research/gilbreath-two-slab-quartic-sharp-leading-constants.md) provides a native cubic **interval** of span (1/384+o(1))L⁴ with count, first and second fixed: the fractional extremal segment contracts about the integer lower-moment center, then [exact interior saturation](https://github.com/eliottcassidy2000/math/blob/99f2a300886d17db1ae9ab1718197cdca803438f/research/contracted-newton-zonotope-exact-distinct-subset-saturation.md) fills it with distinct sites. Use this family in one tail and its aligned complement in the other. This fixes all combined grades through three and gives quartic coarse step D. A native grade-four bank in O(D^(1/5)) slots fills this pitch by the [adjacent-step recursion](https://github.com/eliottcassidy2000/math/blob/7abedf391535529f44442a95491a3dfb90b1700a/research/gilbreath-two-slab-cubic-sharp-leading-interval.md) (one further application). The reserve is o(L) if D≪L⁵, so the sharp constant survives.

## The resonant interval for smaller separation

Reserve R initial positions of each slab, with R=K√D rounded up for a sufficiently large fixed constant K. For D≪L² this is o(L). Within each remaining aligned tail take length M divisible by four, M=L−o(L). We construct a coarse ordered list of exact reflected profiles, not just two extremes.

Use the slackened inner and outer half profiles from the diameter construction, adding a small odd correction to the second profile and centered quadratic corrections as needed. This gives fractional profiles for a left centered first moment ranging from 0 to H, where H is even and D H=(1−o(1))L³/16. Parameterize them by affine interpolation. The left centered second increases by D h at parameter h, so reflection in the common midpoint keeps the joint second moment fixed. Reflection also fixes the first and the centered third exactly. Only even integral h are used; as in the diameter proof these give integer native first and second binomial targets. The profile slack may be chosen to tend to zero but dominate L/D, D/L³, and log L/L.

At each such h, round the native binomial third and fourth moments of the interpolated profile to their nearest integers, **without** changing the lower ones. This small change can be represented by perturbed fractional weights with the same slack: in normalized power coordinates (powers of u/M) the moment error is O(M⁻³). Solve for a degree-four polynomial weight correction using the 5×5 monomial Gram matrix divided by M. That Gram matrix tends to the positive definite integral Gram on [−1/2,1/2], so the correction per slot is O(M⁻⁴). Apply degree-four exact interior saturation to get an actual subset at each h, and reflect it in the other tail. This is a family of distinct-slot representations, one separate subset for each target, not a claim of moving between them by one flip.

For such a reflected pair the varying fourth moment equals
```
D³ h/12 − D a₃^cent/6 + a₄^cent/12
```
relative to the first profile. The last two quantities, before rounding, are affine in h and range by O(L⁴), O(L⁵) respectively; rounding causes only O(D+1) in the displayed expression since the lower terms were already exact. Thus successive even h give an increasing list with step (1/6+o(1))D³, uniformly, and span (1/192+o(1))D²L³.

Finally use a disjoint fine bank on the R initial positions of both slabs. A native cubic interval of span Ω(R⁴) in aligned reserves gives step D and span Ω(DR⁴) at grade four via complementary placement. Its pitch is filled by the same native quartic residue bank of width O(D^(1/5))≪R, leaving an exact fine interval of span Ω(DR⁴). Take K large enough that this spans every coarse jump of order D³. Both parts have their own fixed lower moments, so their union has all required lower moments independently of the selected coarse/fine positions. The resulting contiguous interval attains the already proved sharp diameter constant.

**Archive transfers.** The [permanent collar hole](https://github.com/eliottcassidy2000/math/commit/f622fe0148d454f2d70dc8f72bf578144eea4faf) is a useful distinction between an increasing endpoint and an actually filled band; here the first-moment pitch separates entire quartic levels. [The Moore 16-column screen](https://github.com/eliottcassidy2000/math/commit/35d1ccdca8816a6530150e441665dbfe87c71829) tests literal named sites after solving a quotient; similarly the interpolation is rounded in the true Newton lattice with a distinct-site lift. [The one-past-dyadic physical handoff](https://github.com/eliottcassidy2000/math/commit/66409f68e01799fb86099274b5f88ae880e75515) separates the budget of a local correction bank from the shape of the global observer; the same distinction yields a small reserve here instead of assuming the coarse reflection can repair itself.
