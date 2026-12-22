# Shared boundary BFS for square-free partial pinches

Use [the open-Petersen boundary budget](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae), m≤t₃+8t₄, where m counts cubic-to-cubic edges and t_r counts those incident to a module at distance <r from the noncubic shore B. Let b count actual edges across B and let f count distinct cubic modules they reach. A single multisource BFS gives |X_r|≤(2^r−1)f for the cubic sites within radius r. At least |X_r|−f edges lie inside X_r, one predecessor per site past the first layer, and b edges join it to B. Its cubic-edge incidence budget is therefore t_(r+1)≤3|X_r|−b−(|X_r|−f)≤(2^(r+1)−1)f−b. Thus m≤127f−9b and
```
N ≤ |B| +(254f−17b)/3
  = |B|+79b−254(b−f)/3.
```
If L=Σ_(v∈B)deg(v), then b=L−2e(B), so every edge internal to the noncubic shore saves 158 modules in the earlier accounting, and each repeated landing at a cubic module saves another 254/3. This gives exact discounts relative to the previously proved coarse bound; neither squares nor arbitrary host selector coverage are settled.

Archive routes: [Collatz inverse-fiber density](https://github.com/eliottcassidy2000/math/commit/c762a11bb4635e24d6dbb91f65530e971f29aa69) for merging visits before counting branches, [named cubic Gram leakage](https://github.com/eliottcassidy2000/math/commit/5052c87337c224a85bc5e4e5b4239ce52f1d1c6d) for the actual cut, [one-sided gcd ownership](https://github.com/eliottcassidy2000/math/commit/0a0e68cdbdc9b751bb655a8556d524fa44f6c70e) for unique predecessor edges.