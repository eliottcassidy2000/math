# Exact Hall decoding with two exterior parents and conservative shifts

The [one-exterior-parent decoder](https://github.com/eliottcassidy2000/math/blob/8805968346c0ff135c0a6e4f64ec6c7a2184ef88/research/erdos600_hall_high_valence_one_exterior_parent_decoder_erdos_20261214.md) anchors each free component directly from a terminal row. Two exterior parents in the same row need not give an anchor. The following extension instead removes their **conservative linear shifts**, and retains the original support as an extra family of linear anchors.

**Model and theorem.** There are h terminal coordinates z, and n exterior coordinates y. After an invertible signed rational diagonal gauge of the exterior, suppose each row with two exterior parents has cost
```
 c_e |y_u − y_v − D_e(z)|,       c_e>0,
```
where D_e is a rational linear form with D_(vu)=−D_(uv). The row may use arbitrarily many terminals. This includes exterior-only rows with D_e=0. All rows with at most one exterior parent may have arbitrary rational coefficients. Assume the D_e form a gradient: there exist rational linear forms P_v with D_(uv)=P_u−P_v, equivalently every exterior cycle has zero sum as a *linear form*, not merely at one trial value of z. Then the exact leakage ratio with positive weighted original source ℓ¹ mass is computable in
```
 2^h (m+n+1)^(2 max(h−1,0)) poly(input bits),
```
where m is the number of rows. This permits arbitrarily many two-exterior-parent crossing rows. If the model fails the gradient condition on k supplied rows only, moving their exterior endpoints into the terminal set gives the same bound with h replaced by at most h+2k.

## 1. Transport terminal shifts through the exterior graph

Construct the P_v by adding linear forms along each spanning forest and check its remaining edges. Substitute
```
 w_v = y_v − P_v(z).
```
Each two-exterior cost is now a pure difference c_e|w_u−w_v|. A row with just one exterior parent gives cost |a_e w_v+g_e(z)| after substitution, and its zero imposes the anchor w_v=L_e(z)=−g_e(z)/a_e. Terminal-only rows keep their own linear forms. The source mass, however, is not a weighted ℓ¹ norm of w. Its exterior contributions are μ_v|w_v+P_v(z)|. Hence **an original zero coordinate gives the additional anchor w_v=−P_v(z)**.

For instance, shifted comparisons with exterior forms u−v−z, v−w−2z, and w−u+3z have potentials (3z,2z,0). All three crossing rows with two exterior parents become ordinary differences after transport. The old zero y_u=0 becomes the nonconstant anchor w_u=−3z; using zero in shifted coordinates instead would change the allowed support information.

## 2. Recover a finite terminal list from the original active rank

Use the [active-minor certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) on the original coordinates. An optimum has a one-dimensional nullspace of its zero row equations **together with** the equations setting its dead coordinates to zero. The shift is invertible and linear in the joint variables (w,z), so preserves that nullspace dimension.

Take a nonempty live terminal set S and contract every active difference equation on the entire exterior, including vertices with original value zero. A component with no anchor would add a free scalar direction to the nullspace independent of the given solution with a nonzero terminal; therefore every component is anchored. Substitute one anchor per component. Any other anchor on that component gives equality between two linear forms from the common family
```
 {L_e : rows with one exterior parent} ∪ {−P_v : exterior vertices}.
```
The remaining terminal equations are these pairwise differences, and active terminal-only rows. There are at most O((m+n+1)²) candidates. Their rank on S is |S|−1. Enumerate this many independent equations after choosing S, normalize a fixed live terminal in S to 1, and solve. This lists the terminal vector of some optimum. Impossible guessed equalities do no harm: every ensuing candidate is evaluated in the actual original objective.

## 3. Conditioned cuts and the all-zero terminal case

For a trial z the exterior alphabet consists of the values of all anchor forms at z, plus zero. At the captured optimum every exterior component has such a value. Each pure difference is Monge on the common ordered labels; each remaining row is unary or constant. The mass μ_v|w_v+P_v(z)| is also unary at fixed z. Therefore the original leakage-minus-trial-mass objective is exactly an ordered min-cut. Use exact rational separation as in the one-exterior result. Computing P_v and solving the small linear systems preserves polynomial coefficient bit lengths.

If z=0, every shift vanishes, and all non-difference rows are unary or zero. Taking coordinatewise absolute values and then one LP finds this branch. Thus neither search needs to assume all terminals are live.

If there are k supplied violations of the gradient condition, promote both exterior parents of each such row into the terminal set. Those rows become wholly terminal, and the remaining shifted comparisons are restrictions of a gradient on the original exterior with the violating rows removed. No row's cost is dropped. This is an extension within the finite Hall model, not a solution of the fixed-order Erdős #600 gap.
