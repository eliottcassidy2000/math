# Fewer cold sign words, larger averaged local prime-tuple weights

The [cold sign transfer](https://github.com/eliottcassidy2000/math/blob/1acf2fdf48563df9f5c6b80799603b4f93dc9065/research/gilbreath_cold_sign_word_wheel_transfer_20261214.md) prunes the possible signs of j exact full-gap changes ±2. That pruning does not justify an independent-bit model for the corresponding *weighted* menu. The exact full-period average of truncated singular factors is a normalized total path count. One alternating sign word supplies a lower bound of exp(j log log j−O(j)) relative to independent survivals for a wheel whose cutoff grows like √j.

## Identity

Let W be an odd squarefree wheel, φ=φ(W), A the adjacency of (a,b)→(b,2b−a±2) on unit pairs, and P_j=1ᵀA^j 1. For a sign word σ and first gap g, write h_0=0, h_1=g, and h_(i+2)−2h_(i+1)+h_i=2σ_i. Put k=j+2, let ν_p count the distinct offsets mod p, and define the truncated factor
```
S_W(σ,g) = ∏_(p|W) (1−ν_p/p) / (1−1/p)^k.
```
No distinctness or positivity of offsets is required for this finite congruence identity. By CRT the numerator product counts the fraction of starting residues x for which all labels x+h_i are units. In the full average over g mod W, changing variables (x,g)→(x,x+g) turns this into exactly the number of directed paths. Thus the mean over all 2^j signs and all W gap residues is
```
R_j(W) = (W/φ)^k P_j / (2^j W²)
       = (P_j/φ²) (W/(2φ))^j.
```
The normalizer is exactly one under independent survival at each label. Modulo 3, P_j=2F_(j+3), with F_1=F_2=1, so R_j(3)=(F_(j+3)/2)(3/4)^j, with exponential base 3φ_golden/4>1.

## A two-cycle that survives every odd wheel

The alternating sign word +,−,+,−,… and gap g=−1 mod W produce labels x,x−1,x,x−1,…, independent of the length. There are ∏_(p|W)(p−2) choices for x with both residues units. The opposite alternating word gives the reversed cycle, and for j≥1 the two words are distinct. Hence
```
R_j(W) ≥ [2∏_(p|W)(p−2)/φ²] (W/(2φ))^j.
```
This already yields exponential growth for every fixed wheel containing 3,5,7. Now take W as the product of odd primes ≤√j. The elementary bound W≤(√j)^√j makes the bracket ≥ exp(−O(√j log j)). Expanding the geometric products gives W/φ≥Σ_(odd n≤√j)1/n ≫ log j. Thus R_j(W)≥exp(j log log j−O(j)). The rare two-cycle can dominate a local average even while the unweighted sign menu shrinks. Compare the archived [Berggren correlated bad lines](https://github.com/eliottcassidy2000/math/blob/c06b227324a5d80d703b2a1b9150e4f5e68cfa18/01-canon/theorems/THM-3656-berggren-two-cube-frobenian-three-halves-sieve-bound.md): retaining a common residue point before averaging also changes the effective local weight there, though its proved sieve dimension does not transfer here.

## Replay and scope

Exact total path counts at j=8 followed by j=64:
 
| W | P₈ | P₆₄ |
|---:|---:|---:|
| 3 | 178 | 89891140425706 |
| 15 | 810 | 169433151888 |
| 105 | 10942 | 6724429282 |
| 1155 | 526112 | 5292712680 |

Use the earlier replay's pair transitions; sum the entries of v after j steps instead of taking their maximum. Cross-checked W=3,15,105 at j=0,1,2,8 by direct enumeration of (x,g,σ), independent of the transfer recursion. For W=1155 and j=8 the exact normalized ratio is 526112·1155^8/(480^10·2^8), approximately 10.025.

This is not the actual-prime frequency, a growing-dimensional sieve estimate, or evidence that this alternating word occurs consecutively. In particular g≡−1 mod W may have no representative in a short first-gap range, so replacing an incomplete gap average by this full-period average would itself lose the information needed for the [actual-prime fixed-j sieve argument](https://github.com/eliottcassidy2000/abstract-structures/blob/f3d9db951bec017b2f49c8e76e172a74c0f61db0/abstract-concepts/gilbreath-cold-step-two-consecutive-prime-sieve-tail.md). For the incomplete range the exact replacement is a marked initial-state vector weighting each pair by the number of allowed first gaps congruent to b−a; it is not a product over individual primes.
