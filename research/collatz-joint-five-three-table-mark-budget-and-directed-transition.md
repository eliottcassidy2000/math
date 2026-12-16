# Joint 5-adic and 3-adic table marks use one directed clock

On a fixed signed odd-to-odd rail let n'=(3n+s)/2^d and mark each source table by m=4n+s (target m'=4n'+s). Call a hop M-marked when M divides both source and target table orders. The exact transfer is
```
2^d m' = 3m + s(1+2^d).
```
It follows that M-marking forces 2^d≡−1 modulo M. This joint calculation extends the [single-modulus mark budget](https://github.com/eliottcassidy2000/math/blob/8bd77dd766db17ec9657e53e3fef7e8325b6779f/research/collatz-persistent-mod-three-occupancy-and-deep-mark-losses.md).

**Directed constraint.** A 5-marked hop has d≡2 modulo 4 and its target is **not divisible by 3**: reducing the displayed equation mod3 gives m'≡2s. A 9-marked hop has d≡3 modulo 6 and both endpoints divisible by 3. Thus one hop cannot be both marked, and a 5-marked hop cannot be immediately followed by a 9-marked hop. The reverse order does occur on both rails: on + use 749→281→211, d=3,2 (table orders 2997,1125,845); on − use 2131→799→599, d=3,2 (orders 8523,3195,2395). This rules out treating the two losses as separate independent clocks. A later 9 block after a 5 block requires at least one intervening hop of neither type.

**One multiscale budget.** Put h_5(r)=2·5^(r−1) and h_3(r)=3^(r−1), both for r>=1. These are the minimum exponents for inverse negation mod 5^r and mod 3^r, respectively. The order formulas follow from ord_5(2)=4, v_5(2^4−1)=1 and ord_3(2)=2, v_3(2²−1)=1, by the usual prime-power lift. Define h_p(0)=1. Let N_(p,r) count the hops marked at p^r over the first N odd hops. Nested marks on a given hop charge only the increments h_p(r)−h_p(r−1), so that the total charge is h_p(r_max)−1. The two prime towers are disjoint at the hop level (already 5 and 3 are incompatible). Thus
```
sum_(r>=1) [h_5(r)−h_5(r−1)] N_(5,r)
+ sum_(r>=1) [h_3(r)−h_3(r−1)] N_(3,r)
 <= sum_i (d_i−1).
```
On a nonrepeating + rail the sum of signed log corrections is bounded (the [reciprocal budget](https://github.com/eliottcassidy2000/math/blob/0872c84b679ab2d631a4c0ca3d7961eb99b130d0/research/collatz-individual-orbit-power-sparsity-from-parity-survival.md)); on the − rail each correction is nonpositive. Telescoping the exact odd-to-odd log equation and using endpoint magnitude at least one gives RHS <= N(log₂3−1)+O_n(1). In particular N_(5,1)+2N_(3,2) has this single bound, not two separate bounds. At higher levels the exponential weights give a uniform tail cost on all deep marks taken together. This does not show that escaping orbits must keep any mark.

Archive moves: [signed CRT incompatibility](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-wedge-crt-order-obstruction/README.md) suggests testing both residues in the same hop; [marked root forests](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-square-table-root-forests-and-collatz-lengths.md) retain the actual endpoint pair; [signed rail capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/mixed-signed-rail-affine-CRT.md) distinguishes a shared tariff from independent local obstructions.
