# The upper CRT suffix wall under cube-scale separation

[Riemann's capped lower wall](https://github.com/eliottcassidy2000/abstract-structures/blob/c9cbf2439963696d27646d14fe72dbab3dda58af/abstract-concepts/gilbreath-crt-capped-common-tail-envelope.md) retains the cap but allows diffusion: its upper wall is the cubic H≤R³. For comparing candidates for the **exact** optimum, [Shannon's spacing bound](https://github.com/eliottcassidy2000/math/blob/3cbceb9af7289b5b5e926522932ab15f25aa194f/research/shannon-gilbreath-crt-cube-scale-effective-roster.md) removes that diffuse possibility. With C=8192, the stronger sharp real-relaxation upper wall satisfies

    H_max(R) = 3R−2 + 6C(1−R)^(7/3) + O_C((1−R)^(8/3)), as R↑1.

An all-depth certificate without prime searches is H≤3R−2+43C(1−R)^(7/3). In particular the relevant vertical band collapses at order (1−R)^(7/3), not the quadratic gap between the line and the cubic.

## Exact envelope

Consider decreasing tail weights 0≤x_i≤b_i, where b_i may be the descending list of distinct available prime reciprocals or simply a constant cap a. Impose the relaxed inequality x_(i+1)≤C x_i^(4/3), and assume C a^(1/3)≤1/4. Put s(x)=−log((1−2x)/(1−x)), M=−log R, and f(s)=log(3 exp(−s)−2). Then log H=Σ f(s(x_i)), and f is strictly concave.

For u∈[0,b_1], let z_1=u and z_(i+1)=min(b_(i+1), C z_i^(4/3)). The sum M(u)=Σ s(z_i) is continuous, strictly increasing, and uniformly approximable by truncation: the geometric x-tail bound and bounded derivative of s apply uniformly. Every admissible M lies in [0,M(b_1)]; conversely the saturated chain realizes every M in that interval. Choose u by M(u)=M.

**The saturated chain starting at that u uniquely maximizes H.** If an admissible x_i first drops below z_i, monotonicity of the transition forces x_j≤z_j at every later site. Up to that crossing the x-chain is above the z-chain; afterward it is below. Thus its log-weight prefix sums are at least those of z, since their equal totals force those prefix gaps back to zero. Strict concavity proves the claim. For the infinite version, use the convex function −f(s)+f'(0)s: its weighted integral of hinges (s−v)_+ has the same ordering because the sum of hinges is the maximum of a prefix sum minus its length times v. Strictness follows from positive second derivative and a differing decreasing sequence.

The sharp lower wall for the same relaxation is obtained by filling the chain from u=b_1 up to log-mass M, with one possibly fractional last entry. Induction bounds each weight by that full chain until the last entry; then the chosen chain already has total log-mass M. Its prefixes therefore majorize every competitor. The final partial entry and subsequent zeros obey the transitions. This incorporates distinct-prime capacities without treating the fractional relaxation as a genuine prime bank.

## A simple exact enclosure and its leading constant

Write d=1−R, v_i=x_i/(1−x_i), so R=∏(1−v_i), H=∏(1−3v_i). With D=H−3R+2, appending a slot gives

    D_new = (1−3v)D + 6v(1−R_old).

Therefore 0≤D≤6Σ_(i<j)v_i v_j. The total of the v_i is at most (8/3)x_1 and that after the first is at most (8/3)C x_1^(4/3), by geometric summation and x≤1/4. Also x_1≤v_1≤d. This gives D≤43C d^(7/3). At rational d, outward enclosure can use cubing rather than floating-point logs.

For the upper wall with constant cap, small u gives z_2=C u^(4/3), z_3=C^(7/3)u^(16/9). The first two slots contribute exactly 6v_1v_2, and the rest change D by O_C(u^(25/9)) by the recurrence and geometric tail. Thus D=6C u^(7/3)+O_C(u^(25/9)). Since d=u+O_C(u^(4/3)), the claimed leading constant follows. In particular the bound is asymptotically sharp in the spacing relaxation. It improves the upper wall in [Fermat's sign-sensitive pruning test](https://github.com/eliottcassidy2000/math/blob/a908978edce69ea34efd24d3e81dd1315131a6fa/research/fermat-gilbreath-crt-two-endpoint-branch-dominance.md) when the coefficient of H is negative and the weaker branch is being tested as a possible exact optimizer. The spacing assumption must not be attached to arbitrary competing tails or to diffuse padding: if comparing unequal masses as in Fermat, apply this bound to the unpadded tail first and transform its R,H afterward.

## Archive transfers and scope

The [two-panel Mondrian clearing ledger](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/mondrian-two-panel-dyadic-clearing-cost.md) suggests preserving the order of adjacent scales, not just their budget. The [Zeckendorf sparse moment recursion](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/zeckendorf-carry-gap-sparse-moment-recursion.md) suggests bounding the omitted scales uniformly before taking a limit. Neither its carry state nor the [Sturmian rotation/palindrome test](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/04-computation/experiments/chessboard_weave_20261006_fib_sturmian.py) transfers: the determining feature here is an order-preserving ratio law with a distinguished first slot, not rotation symmetry. This result constrains fixed-carrier maximizers. It does not decide arbitrary ties, prime adjacency, or Gilbreath.
