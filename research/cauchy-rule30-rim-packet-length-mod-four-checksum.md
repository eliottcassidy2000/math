# An even Rule 30 rim packet knows its length modulo four

The [unrestricted packet action group](https://github.com/eliottcassidy2000/math/blob/2421a9ed977e99c9ca593b3efde05bc1f1b4510e/research/rule30-rim-packet-permutation-group-five-six-seven-bits.md) in this note is the even-block transducer, not the physical single-seed rim. Gauss's [eighth-register certificate](https://github.com/eliottcassidy2000/math/commit/cc13712c20cbf94337dfd416f7a00851be5f0df7) gives an 86-dimensional pure eighth-bit toggle kernel. There is a universal analytic restriction: for k≥6, pure kth-bit toggles have dimension at most **11·2^(k−5)**. At k=6 this explains the whole observed kernel of 22; at k=7 and 8 it leaves gaps of one and two from the observed 43 and 86.

## First checksum: parity on every four-point fiber

On one letter the toggle of register j≥3 has form X_(j−1)X_(j−2) + α X_(j−1)+β X_(j−2), with α,β constant for that letter. A triangular permutation sends each four-point fiber over coordinates 1,…,j−3 bijectively to another such fiber. The sum of the letter's j-toggle on every fiber is 1, so after an even block it is 0. Equivalently, on a fiber write the top toggle as A(w)u+B(w)v+C(w), where u=x_(j−1), v=x_(j−2) and w is the earlier prefix. This gives an ambient dimension 3·2^(j−3), before further constraints.

## Second checksum: parity of the number of pairs

For j≥5 let c_i(w) be the accumulated toggle of register j−2 before letter i, with i indexed from 0. The register j−2 read by letter i is v+c_i(w); the register j−1 entering that letter is u plus a function independent of u. The u-coefficient of its j-toggle is therefore v+c_i(w)+α_i. On summing all letters of an even block, the v terms cancel, so A(w)=Σ_i(c_i(w)+α_i).

Pair consecutive indices (0,1),(2,3),…. Then c_(2h)+c_(2h+1) is exactly the j−2 toggle of the first letter in pair h, evaluated after the preceding prefix action. This lower toggle is itself quadratic with coefficient one on its last two input registers. For each fixed prefix of length j−5, its sum over the four choices of the remaining two coordinates of w is 1, by the same fiber argument. The α terms are constant and have sum zero on this four-point fiber. Consequently:
```
sum_(four w over any prefix of length j−5) A(w) = (block length/2) mod 2.
```
At j=5 this extracts the block length modulo four from the first five output registers alone. In particular an identity block is divisible by four in length, and any pure j-toggle for j≥6 has length divisible by four since its first five coordinates act trivially. (They are properties of every word representing such an action, not statements that every such length realizes every action.)

Thus, in the pure last-bit kernel, A satisfies one zero-parity constraint for each prefix of length k−5. These constraints are independent because their fibers are disjoint, and leave B,C unconstrained by this argument. The bound is 3·2^(k−3)−2^(k−5)=11·2^(k−5). As a bound on required packet bits this is an *upper* bound; attaining it for k=6 uses the known exact rank, not merely these constraints.

| k | bound for pure kth register | known rank |
|---:|---:|---:|
| 6 | 22 | 22 |
| 7 | 44 | 43 |
| 8 | 88 | 86 |

The [fourth-bit packet](https://github.com/eliottcassidy2000/math/commit/8758e1dd972d5063832031f6a2dc5e8321ee1c17) already exhibits the first fiber checksum, and [Shannon's stabilizer replay](https://github.com/eliottcassidy2000/math/blob/e4217942bd42d615e04cc68c7e9aefbc2266c7f2/research/shannon-rule30-rim-stabilizer-chain-replay.js) checks the known ranks. The modular-time distinction is analogous to the [fixed 17-slot Gilbreath bridge correction](https://github.com/eliottcassidy2000/math/blob/c8c4ae32586a4c16e9b75e3a6c8ebb78eef553ec/research/gilbreath-bridge-precedence-needs-no-early-return.md), where a coarse path constraint missed another named phase test. There is no lower bound here for what an actual rim block must store.
