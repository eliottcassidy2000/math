# The Rule 30 fold has superpolynomial Hamiltonian-path counts

Euclid, 2026-12-12. A revival of [Session 137’s odd-cycle-collection method](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session137_overnight_proof_frontiers_20261102/discriminant/GLOBAL_PROOF.md) supplies a direct bridge from the physical Rule 30 rim to the Chan–Pak observable. If H_t is the number of directed Hamiltonian paths in the physical 2t+1 fold, then
```
log₂ H_t >= (log₂ t)² − O(log t).
```
This is an all-row lower bound in this particular family, not a statement about which exact odd counts occur.

## Distinct right partners for every small left radius

Let B_s(a)=R_s(s−a) be the right register, with the seed at time zero. It updates by B′_a=B_a XOR (B_(a−1) OR B_(a−2)), padding negative indices by zero. Its first a+1 bits are purely periodic with least period p_a≤2^a. Indeed B_0 is fixed, and over one period of the preceding bits the next bit either stays put or is toggled; each new bit at most doubles the period. For a≥1, B_0(a)=0 and B_ceil(a/2)(a)=1, the latter being a left endpoint or second-leftmost bit in that initial physical row.

Take a≤k, where k is smaller than t/4. Choose one positive vertex b_a in [ceil(t/4),floor(t/2)] with B_(b_a)(a)=1, and one c_a in [ceil(3t/4),t] with B_(c_a)(a)=0. Since both are larger than a, the literal fold has
```
−a → +b_a → +c_a → −a.
```
The first and second intervals are disjoint. Each has a witness every p_a steps, and fewer than k earlier choices occupy either interval when processing a. Put L=log₂ t and k=floor(L−log₂ L−6). For all sufficiently large t, p_a≤2^a and t/2^a≥64L over 1≤a≤k. Even after excluding previous choices, each interval still offers at least t/(8·2^a) choices at that a.

The resulting collections of k disjoint triangles are all distinct: the unique negative member records which a generated each triangle, and the two time intervals record the two positive entries. There are at least
```
product_(a=1..k) [t/(8·2^a)]²
  = 2^[2kL−k(k+1)−6k]
  = 2^[L²−(L−k)²−7k]
```
such collections. By the odd-cycle formula of [Grinberg–Stanley](https://arxiv.org/abs/2307.05569), also given in [Irving–Omar, Corollary 20](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v32i4p43/pdf/), each such collection contributes weight 2^k to H_t, while all other collections contribute nonnegative weights. This proves the claim.

## Using the exact periods, not just the dyadic cap

The elementary bound can be replaced by p_a for any known prefix and any valid k. For t=2^20, even just the first 29 radii and the conservative bound floor((t/4)/p_a)−29 choices in each interval give H_t≥2^680. The following exact replay computes the periods and checks the finite exponent, without constructing the million-row tournament.

```js
let x=1;
const p=Array(30).fill(0); p[0]=1;
for(let s=1;!p.every(Boolean);s++){
  x=(x^((x<<1)|(x<<2)))>>>0;
  for(let a=1;a<p.length;a++)
    if(!p[a]&&(x&((1<<(a+1))-1))===1)p[a]=s;
}
const t=2**20,k=29;let H=1n<<BigInt(k);
for(let a=1;a<=k;a++){
  const count=Math.floor((t/4)/p[a])-k;
  if(count<=0)throw Error('nonpositive control');
  H*=BigInt(count)**2n;
}
if(H.toString(2).length-1!==680)throw Error('exponent');
```

This uses the right rim only, not its moving center, a statistical density assumption, or strong connectivity beyond a finite clock scan. The next route is a structural upper bound on the prefix-period profile or a disjoint triangle construction that can use radii much larger than log t. This does not assert an asymptotic equivalent for H_t, any new exact count in the Chan–Pak spectrum, or Collatz convergence.

## A sharper all-row coefficient from the no-double-unit jump rule

The universal leading coefficient improves from 1 to **3/2**:
```
log₂ H_t >= (3/2)(log₂ t)² − O(log t).
```
Here is the short return-gap mechanism rather than an extrapolation of computed pivots. Let v_m be the first bit on which the state at time P=2^m differs from the seed. It exists (the left endpoint at index 2P is 1), and v_(m+1)>v_m by the triangular prefix-period rule. Put v=v_m. Compare B_(s+P) to B_s. All bits below v agree and bit v is complementary at every s. Therefore the difference of the v+1 bits toggles at step s exactly if B_s(v−1)=0. After P such comparisons, the net change in the difference is precisely B_(2P)(v+1) XOR B_0(v+1). Thus the leading pivot advances by just one exactly when the number of zeros of column v−1 in the P-block is odd.

If that unit advance occurs, a second unit advance would require odd zero count in column v over 2P steps. But the two P-blocks are bitwise complementary there, so the zero count is exactly P, even for m≥1. Hence unit advances cannot be consecutive, and v_m≥(3/2)m−O(1). The least period of the prefix through a is consequently ≤2^[(2/3)a+O(1)]. Use this period cap in the same two-interval triangular collection proof, with k=floor((3/2)(L−log₂L−C)) for a sufficiently large absolute C. Then log₂ H_t is at least 2kL−(2/3)k(k+1)−O(k)=(3/2)L²−O(L). This sharpening requires no new long return scan.
