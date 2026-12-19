# Source trace: uniform image growth versus bounded coordinate scaling

At [original Project Zeros P.M50779 lines 109–118](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L109-L118), `w918867` identifies relative growth of the local image under a **single uniform** nonnegative shift with shift times size of the rational image. It invokes `w178566` to put the lifted kernel into the right target, `w257410.w194706` to compare image growth plus kernel growth, and the dimension-addition theorem `w322504.w361357` to replace the corresponding source growth. The cancellation is legitimate because the subtracted extended-real term is finite. In [reading edition lines 115–124](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/f20031208292fad021f0f4433de15fa0b350dc5a/Edition/P/Auxiliary/L/LocalMapDefectsAndReduction.lean#L115-L124), the corresponding declarations are `rel_map_lift_shift`, `lift_kernel`, `rel_map_shift_add_kernel_growth`, and `dim_eq_map_add_ker`. The snippet is unchanged on reading-edition main. The adjacent source theorem `w128237` gives the determinant shift only for rationally surjective t on S, a separate hypothesis. This is an exact textual comparison, not new Lean compilation.

## Ordinary integral lattices: the complete cap-B readout

Let T have r independent integral columns in m marked rows; for a size-r row set I let ν_I be the p-valuation of its maximal minor (∞ when zero). For an integer nonnegative row-shift vector a, multiply row i by p^(a_i). The p-length of the resulting full-rank column image inside its saturation is the valuation of the maximal determinantal divisor,
```
F_ν(a) = min_I (ν_I + sum_{i in I} a_i).
```
This follows directly from Smith normal form; each individual minor is multiplied by the indicated power. All uniform shifts a=(v,…,v) therefore give only F_ν(0)+rv, exactly the rank slope in the ordinary model. Nonuniform shifts can reveal more, but under cap B they still forget a precise amount.

For each I put a_i=0 on I and a_i=B elsewhere. Its read is
```
c_I = min_J (ν_J + B·|J\I|).
```
These binom(m,r) physical corner reads determine every admissible read with 0≤a_i≤B, by the identity
```
F_ν(a) = min_I (c_I + sum_{i in I} a_i).
```
One inequality is immediate from c_I≤ν_I. For the reverse, for each J,I the cost B·|J\I| plus sum over I of a_i is at least the sum over J of a_j: the rows in J\I can each cost no more than B. Take the same two minima. Thus two images have identical tested scale functions on the whole box iff their labeled c-vectors agree. This holds even for real choices of a at the level of the formula, but no real-exponent p-adic matrix operation is asserted.

## How much can the cap forget?

If all finite ν_I are known to lie in [0,H], B=H+1 suffices to recover all finite valuations *and the zero-minor pattern*: a finite ν_I wins its own corner, whereas any competitor at a zero I costs at least B. The cap B=H cannot suffice in general. For a line in two dimensions the matrices with columns (1,p^H) and (1,0) agree throughout the cap-H box, since the first-row contribution wins (or ties) at every allowed point, but their second minors differ. With no prior height cap, no finite collection of bounded shifts distinguishes those families at every depth. Fixing more coordinates does not repair this; append common independent coordinate columns to obtain the same issue in higher rank.

Replayed 21576 bounded readouts on integer matrices and p=2,3,5 against the exact maximal-minor calculation. This result is a marked-coordinate extension of the ordinary [Smith line-profile comparison](heraclitus-project-zeros-marked-line-smith-profile.md), and does not lift anisotropic shift maps into the abstract Lean local model or recover geometric shtuka descent.
