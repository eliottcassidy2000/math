# Two boundary drivers give a mixed carry on four actual prime windows

The [one-gap delayed-carry witness](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) and [common-driver straddle budget](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md) isolate a single extreme. With **both** extremes free, the shared inner tape still gives two independent pre-apex registers, but the final comparison has a genuine interaction. A depth-six actual-prime rectangle below agrees in complete comparison signs and residues for five full rows, and the four apices are not an additive function of the two marks even modulo 6.

## 1. Exact two-sided transport

Write the top half-gap row as (x,g₁,…,g_(d−1),y), where d is the apex depth and g is fixed. Before the final comparison the two boundary paths never depend on the other marked input. After d−1 steps the only two entries are
```
 A=F_L(x), B=F_R(y), where
 F_L maps through z↦|z−(D^j g)_0|, j=0,…,d−2,
 F_R maps through z↦|z−(D^j g)_last| with the same j's.
```
This follows from each cell's contiguous support: at row j<d the two edge supports omit the opposite extreme. The common core supplies the two independent driver tapes. At the final step H(x,y)=|A−B|. In any prescribed strict pre-apex sign chamber each map is affine of slope +1 or −1 on its feasible interval.

Order the two transported left values a₀≤a₁ and the two transported right values b₀≤b₁. With H_ij=|a_i−b_j|, the signed mixed difference is
```
 H₁₁ − H₁₀ − H₀₁ + H₀₀ = −2 length([a₀,a₁] ∩ [b₀,b₁]).
```
One proof is to integrate the derivative of |t−b₁|−|t−b₀| from a₀ to a₁. That derivative equals −2 on (b₀,b₁) and zero off it, with endpoints irrelevant. In input order a reflected branch just reverses the corresponding sign of the mixed difference.

Suppose each original seed pair differs by exactly M and both choices fit its same sign chamber. Both transported intervals have width M. If their start difference is t with 0<|t|<M, their overlap has length M−|t|, so the mixed residue is 2|t| modulo M. A disjoint rectangle has no interaction; equal starts have interaction −2M but no mixed residue. This is the exact obstruction to replacing the two-register comparator by any additive sum of a left correction and a right correction. It does not contradict transporting the two registers separately and then comparing them jointly.

A useful interval certificate follows immediately: with common marked chamber and admissible left set a₀+M[0,k] and right set b₀+M[0,l] (integer ranges, reorient if necessary), the exact set of apex heights is
```
     { |a₀−b₀+Mt| : −l≤t≤k, t integer }.
```
Thus reaching 0 modulo q is exactly one linear congruence in a bounded integer interval. This is exact for independent endpoint choices on integer inputs; it is an outer bound when primes need not realize all Cartesian choices.

## 2. A depth-six rectangle of actual consecutive primes

The four rows below vary the left and right end half-gaps by M=6, with fixed middle half-gaps (3,2,1,2,1). They are written in the order (x₀,y₀),(x₁,y₀),(x₀,y₁),(x₁,y₁). The positionwise residues of the prime lists agree modulo 12.

- 959449, 959461, 959467, 959471, 959473, 959477, 959479, 959489
- 24093037, 24093061, 24093067, 24093071, 24093073, 24093077, 24093079, 24093089
- 8445949, 8445961, 8445967, 8445971, 8445973, 8445977, 8445979, 8446001
- 8619397, 8619421, 8619427, 8619431, 8619433, 8619437, 8619439, 8619461

Every comparison sign in every one of the first five comparison rows is identical across the four lists (ties in the shared inner part are allowed and shared). Their actual row entries also agree modulo 6 through row five. Both boundary paths are strictly falling up to the final comparison. The left cumulative drop is 4 and the right drop is 2, giving transported intervals [2,8] and [3,9]. Thus
```
                 right 3  right 9
        left 2       1        7
        left 8       5        1
```
The mixed difference is 1−5−7+1=−10 ≡2 mod 6. Here the base and double-shift outputs agree, but the two single shifts do not combine additively. Trial division of each integer in the four spans independently checks consecutiveness. Also, the four final squares agree modulo 6. In fact every such equal-period rectangle has this square alias at the last gate: each signed difference is congruent to a₀−b₀, so all four absolute outputs have the same square modulo M even when their residues have a nonzero mixed difference.

A sorted-hash pass with exact collision verification on odd primes through 25,000,000 found these example depths, with the largest depth searched being 8:
    
| M | largest depth found (not a global optimum) | transported intervals | mixed difference |
|---:|---:|---|---:|
| 6 | 6 | [2,8], [3,9] | -10 |
| 12 | 4 | [8,20], [3,15] | -14 |
| 30 | 2 | [5,35], [1,31] | -52 |

The exact key was the complete middle half-gap word, residue of the first core prime mod 2M, both outer gap residues modulo M, and both signed boundary prefixes. A Cartesian rectangle in its seed-pair dictionary was then tested only when both seed shifts were exactly M. Separately, extending the one-sided M=30 search through 60,000,000 did not improve depth eight in that modulus: in the same common-tail, equal-label-residue family it found one distinct-seed match at tail length 10 and nine at length 9, none ending in a first strict opposite-sign comparison at those depths, and no matches of tail length 11. This does not conflict with the [depth-nine modulus-6 witness](https://github.com/eliottcassidy2000/math/blob/cd1ee960f51fae0679b1cd4a1976a6a9196398ce/research/gilbreath_delayed_carry_depth_nine_exact_one_period_20261214.md).

## 3. Arbitrary depth as an integer construction; prime realization conditional

Fix d and choose an inner positive tape with a strict comparison diagram, multiply it by K divisible by all primes at most d+2 and by 2, and set M=mK for any integer m≥3. Use all-falling boundary seeds equal to the relevant cumulative drop plus a₀=K or a₀+M on the left, and b₀=2K or b₀+M on the right. The construction has complete pre-apex sign agreement and nonzero mixed residue 2K modulo M. At arbitrary fixed depth this is unconditional on integer tapes.

Under Dickson's conjecture each of the four packets is realized by genuine consecutive primes. All prescribed shifts in each packet are multiples of 2K, hence admissible at the small primes; beyond them their number is smaller than the prime. Fix the start to 1 mod 2M and cover every undesired intervening integer shift with its own auxiliary prime exceeding the full packet diameter and not dividing 2M, by CRT. No designated shift is killed by one of those primes. Dickson on the resulting linear forms then gives exactly the named sequence, separately for all four packets. This explains the extra hypothesis for arbitrary-depth prime realization. Neither the local rectangle nor the conditional construction establishes a wall failure on the prime-2 anchored tape.
