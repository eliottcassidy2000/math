# Joint maximum-attainment law at the three post-spill horizons

The [three word classifications](https://github.com/eliottcassidy2000/math/blob/8def182262dfd0515973aa4fe5cedc256c126879/research/collatz-common-suffix-three-n-horizon-two-maximizing-words.md) give a joint law rather than just three separate maxima. On a fixed rung let `M_i` indicate attainment of the maximum at horizon `3n+i`, n≥2, and write `σ=2^(−3n−3)`. A seed can attain the middle maximum **only if it attains the other two**, independently of how its admissible high carry is chosen.

Let A be the `Z=−23 mod 2^(3n+4)` cylinder and B the `Z=−15 mod 2^(3n+2)` cylinder. Let p_A denote the terminal-pass probability on A at 3n+2 and p_B the corresponding probability on B at 3n. The joint nonzero pattern masses are:

| (M₀,M₁,M₂) | Relative seed mass |
|---|---:|
| 111 | 2σ |
| 101 | 4p_A σ |
| 100 | (2−4p_A+16p_B)σ |
| 001 | σ |
| Remaining | all in 000 |

The two conditional probabilities belong to the sharp relaxed interval [5/32,7/32], **independently**. With the sufficient valuation condition on each carry from the [terminal-carry result](https://github.com/eliottcassidy2000/math/blob/5e1ab8d054b4fd3053c61b1d035dcc75cab6f076/research/hardy-collatz-terminal-spill-square-guard-correlated-carry-density.md), both are 1/6 and the four masses above are `(2, 2/3, 4, 1)σ`. The maximizer set in the union of the three horizons has mass `(5+16p_B)σ`: changing p_A changes which horizons a seed maximizes, not whether it maximizes at least one.

## Derivation

Cylinder A has mass 4σ. Its first 3n pass word ends in a pair, so the next test fails. Only the last terminal test can make its attainment pattern 101 rather than 100. Write `Z=−23+2^(3n+4)t`; the terminal identity gives `x_(3n+2)+7=4·9^n t`. The low carry on this cylinder is 11 mod128, so the normalized terminal read is `9^n t+1+32f(t)`. The odd coefficient and fixed low residue give the same mod32 forced and optional classes and the same isometry criterion as on B. The cylinders are disjoint even mod64, so their high-carry assignments can be independently chosen in the relaxed model.

Cylinder B has mass 16σ. Its stronger subcylinder `Z=−15 mod2^(3n+5)` has mass 2σ and is precisely the middle-horizon maximizing set. The terminal read at 3n is a forced square on that subcylinder: in `Z=−15+2^(3n+2)t` it has t≡0 mod8, so the normalized read on B is 1 mod8. The 3n+2 word classification also includes this entire subcylinder. The remaining terminal passes on B therefore add only to pattern 100. Finally, the class `3Z+29=0 mod2^(3n+6)` has mass σ and attains only the last maximum: its word starts with 10 and the pair train begins too late for either shorter maximum. This proves the table.

These are dyadic guard densities in the marked seed model. Choosing the high carry independently on the two cylinders for sharpness does not construct a single integral tape or a square join.
