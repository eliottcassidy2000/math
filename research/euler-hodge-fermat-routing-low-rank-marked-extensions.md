# Low-rank marked extensions have a smaller routing budget

Extend the [shared subset-sum Fermat compiler](hodge-mumford-fermat-ruling-four-russians-marked-extension-compression.md). Suppose the marked extension matrix B in F_p^(r×h) has rank at most ρ, where 1≤ρ≤min(r,h). Its bounded-incidence routing size is
```
O((r+h+ρ) log₂ p
  + ρr log₂ p/log₂(2+r)
  + ρh log₂ p/log₂(2+h)).
```
The resulting Fermat degree bound is the kth root of this quantity (plus one), with the same h named ruling flags. In particular binary square matrices of rank ρ take O(n + nρ/log(2+n)) routing cells, not O(n²/log n).

Factor B=UV over F_p, with U of size r×ρ and V of size ρ×h. Use least nonnegative integer representatives and run the previous shared subset-sum routing on the two matrices in succession. Orient each circuit in whichever direction gives the better logarithm (transposing it back by linear circuit reversal if necessary). Keep the ρ interface outputs named, join by copy gates, and attach the flags to the same final relations as before. The integer product of the representatives need not be the least-residue lift of B, but differs by a matrix pW. Each added pW term is an integer combination of the old p-torsion relations; adding it to a cap is a unimodular relation-row operation. It leaves the marked extension unchanged, including its named lifts and the coefficient of each flagged cap. All the auxiliary additions and copies eliminate their newest generators, so the input presentation before capping still has the required free H₁ and zero H₂. The saving uses rank only in the routing; no geometric strengthening of the Fermat packing theorem is required.

## Matching binary square lower bound within this compiler model

There are at least 2^[ρ(n−ρ)+ρn−ρ²] distinct binary n×n matrices of rank exactly ρ: take two arbitrary blocks of sizes ρ×(n−ρ) and (n−ρ)×ρ and multiply the vertical matrix with top block I_ρ by the horizontal matrix with left block I_ρ. The two arbitrary blocks are read back verbatim from the product. For ρ near n this elementary family alone is too small; instead use a freely chosen invertible ρ×ρ top-left block A, the same arbitrary strips B₁,C₁, and the forced lower-right block C₁A⁻¹B₁. Since |GL_ρ(F₂)|=2^(ρ²) times the product of (1−2^−j), there are 2^[2nρ−ρ²−O(1)] such matrices. All give distinct *named* extensions.

The previous constant-arity finite-coefficient circuit count now gives N+n=Ω(nρ/log(2+n)), since for the only interesting range N≲n² one has log(n+N)=O(log(2+n)). Counting the named terminal flags costs Ω(n) in the same input complex. This yields the matching Ω(n+nρ/log(2+n)) worst-case routing size in the stated compiler model. This is not a universal lower bound for Fermat cycle constructions with a different encoding.
