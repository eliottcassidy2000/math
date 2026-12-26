# Uniform all-burst count along a fixed odd-core 110 rail

**PROVED** for the literal one-recharge return subclass, positive integers only, with a uniform finite length error. This neither rules out a single exceptional perpetual ray nor gives independent successive observations on a fixed positive input.

Use the [one-recharge trailing-one return](https://github.com/eliottcassidy2000/each-problem/commit/e1ae6792068eea7e8d1a71515c029d67a3f4f179) at t=2,u=1. In z=(n+5)/4 coordinates it becomes, writing d=T−2,
```
z'=(9/8)(3/2)^d z − ((3/2)^d−1),
3+d=v₂(9z−8).
```
A complete burst starts when v₂(z)=3j, j≥1, writes z=8^j a with a odd, takes j−1 d=0 returns, then the recharge
```
D=v₂(9^j a−1)≥1,
z_new=3^D(9^j a−1)/2^D+1.
```
This follows by iterating z→9z/8 for d=0 until v₂(z)=3. If the starting valuation is not a positive multiple of three, the next complete burst does not exist. For each fixed positive odd a and initial rail n=4·8^ℓ a−5, ℓ≥1, the first burst always exists.

Let C_r(Y,a) count 1≤ℓ≤Y giving at least r successive complete bursts. Put ρ>1 for the root ρ³=ρ²+1, γ=log₂ρ≈0.55146. Then for integer r≥2 and Y≥1,
```
C_r(Y,a)=Y p_a 7^(−(r−2))+O(Y^γ),
p_a=0,2/7,1/7,1/7 for a≡7,3,5,1 mod 8 respectively.
```
The implied constant is absolute, **uniform in r and even in the positive odd parameter a**. In the a≡7 case the count is identically zero. C_1(Y,a)=Y. Thus all sufficiently long accepted rail prefixes (r≥2+(1−γ)log_7Y) number O(Y^γ), but they need not be empty.

## 1. One reset, exact precision cost and finite prefix language

Use the free coordinate w=z/2 on even z. Choose a complete burst with marks j,D≥1. The initial odd a=z/8^j must satisfy 9^j a≡1+2^D mod 2^(D+1). This selects exactly one residue of w modulo 2^c with c=3j+D. On each such progression, increasing w by 2^c increases the next w by the odd integer 3^D9^j (read directly from the burst formula). Thus the inverse branch is an affine 2-adic bijection from the full next w register onto its single initial cylinder. Any specified subsequent k-bit read adds precisely k bits. Distinct burst words give disjoint cylinders at the same length in bursts.

Under uniform w in Z₂ the one-burst density is ∑_{j,D≥1}2^(−3j−D)=1/7. After any named accepted burst the next w is uniform over Z₂ in this measure. These statements use bijections on named residue classes, not an assumption that the trajectory of one integer is random.

The cost-generating polynomial series for one burst is
```
F(x)=Σ_{j,D≥1}x^(3j+D)=x^4/((1−x^3)(1−x)).
Σ_{k≥0}F(x)^k=(1−x)(1−x^3)/(1−x−x^3).
```
The number U_c of distinct completed words of arbitrary burst length and cost c is O(ρ^c): the displayed rational generating function gives the constant-coefficient recurrence U_c=U_(c−1)+U_(c−3) for c>4, with finitely many initial values; induction against ρ^c proves the bound.

## 2. Uniform cylinder approximation, including unfinished words

Let E_s be the accepted event of at least s further bursts for uniform w, whose Haar mass is 7^(-s). Fix precision M≥0. Words of s complete bursts of cost ≤M are disjoint dyadic cylinders, at most Σ_{c≤M} U_c=O(ρ^M) in number.

For every longer accepted word, stop at the last completed prefix of cost c≤M before its next burst crosses M. On the resulting w register, that next burst has cost 3j+D>R=M−c. If 3j>R, then w is divisible by 2^R, one residue cell. Otherwise j≤R/3 and D≥R−3j+1, so a=z/8^j satisfies 9^j a≡1 modulo 2^(R−3j+1). Together with w=2^(3j−1)a this gives at most one residue cell modulo 2^R for each j. There are at most 1+floor(R/3) such cells. Transport them through the named inverse prefix: each becomes a single original cell mod 2^M, by the exact affine lift.

Consequently the entire unfinished portion is contained in O(Σ_{c≤M} ρ^c(M−c+1))=O(ρ^M) cells of level M. This also bounds its Haar mass by O(ρ^M/2^M). The number of completed and covering cylinders and all constants are uniform in the desired burst count s.

Any isometric bijection from Z₂ onto Z₂ pulls each dyadic cell back to a single congruence class of the same depth. For ordinary indices in any interval of length Y, one cylinder has count Y times its Haar mass plus error at most one. Use M=ceil(log₂Y) and the completed/unfinished partition above to get Y·7^(−s)+O(Y^γ), uniformly in s. The same argument conditioned on w even divides the preimage modulus by at most two, preserves the error order, and gives the appropriate conditional Haar mass.

## 3. Fixed odd high coordinate: the four residue cases

In the original rail the first recharge is evaluated at y=9^ℓ a. For distinct integer ℓ,ℓ', LTE gives v₂(9^ℓ−9^ℓ')=3+v₂(ℓ−ℓ'). In the following normalized coordinates this is exactly equality of input and output distances, hence an isometric bijection on each finite dyadic residue ring (injectivity and equal cardinality).

- a≡7 mod8: D=1 and z_new=(3y−1)/2≡2 mod4. The second complete burst is impossible for every ℓ.
- a≡3 mod8: D=1 and z_new/4 is an isometry of the ℓ register. Thus w_new=z_new/2 is uniform *conditioned to be even*, whose probability for an accepted burst is twice the unrestricted even-z probability, 2/7. After that burst the returned w register is unrestricted uniform. The cylinder approximation in §2 applies with at most one bit removed from each preimage modulus. This proves the formula at every r uniformly.
- a≡5 mod8: D=2 and z_new/2 is an isometry of the ℓ register. Apply §2 directly with s=r−1.
- a≡1 mod8: the LTE equality makes ℓ→9^ℓ a an isometric parametrization of 1+8Z₂ (after dividing differences by 8). There is a unique 2-adic ℓ* with 9^ℓ* a=1. For D≥3 fixed, v₂(ℓ−ℓ*)=D−3 selects one progression modulo 2^(D−2); its parameter indexes the normalized output w_new=z_new/2 isometrically, since v₂(w_new(ℓ)−w_new(ℓ')) = v₂(ℓ−ℓ')−(D−2). On each progression the post-burst event has mass 7^(−(r−1)) and the count estimate of §2 with Y replaced by the progression's actual size.

For the last case sum over D−2≤ceil(log₂Y). Each progression has length ≤Y/2^(D−2)+1, so the total error is O(Σ_{j≤M}(Y/2^j+1)^γ)=O(Y^γ). All larger D fall into one residual congruence class mod 2^M, hence O(1) indices and O(1) expected mass, uniformly in the high coordinate a. The progression masses sum to one. Except for a nonexistent positive ℓ with y=1, no ordinary index is lost. This proves the claimed estimate.

The exact geometric reset also proves that the set of ℓ with infinitely many complete marked bursts has natural density zero for each a. A density-zero set is not necessarily empty.

## Archive transfer and replay

- [October atomic tail reset](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/atomic_tail_reset_20261029/ATOMIC.md) separates canonical source atoms and Haar cylinder tails. Here the unfinished residue cells explicitly account for all ordinary indices; stopping at a completed word alone would not give a uniform error.
- [Defected resonance ladder](https://github.com/eliottcassidy2000/math/commit/657c77846415430de603e501a042642a7e9a09c2) keeps the charge of an actual excursion.
- [Critical marked bit budget](https://github.com/eliottcassidy2000/math/commit/6f196985853a9e0ad5efcee305caf9fa1edefd12) reads precisely the bits spent in the original source. Our error here is a count on a rail's index ℓ, not a count of all n below the same Y.

Finite exact native-burst replay, a=1,3,...,15 and ℓ≤4096, 32,768 source indices. The following counts up to five complete bursts:
```js
function v2(x){let k=0;while((x&1n)===0n){x>>=1n;k++}return k}
for(let a of [1n,3n,5n,7n,9n,11n,13n,15n]){
 let Y=4096,ct=Array(5).fill(0);
 for(let l=1;l<=Y;l++){
  let u=9n**BigInt(l)*a-1n,d=v2(u),z=(3n**BigInt(d))*(u>>BigInt(d))+1n;ct[0]++;
  for(let r=1;r<5;r++){let v=v2(z);if(v%3!==0||v===0)break;ct[r]++;
   let o=z>>BigInt(v),u=9n**BigInt(v/3)*o-1n,d=v2(u);z=3n**BigInt(d)*(u>>BigInt(d))+1n;
  }
 }
 console.log(Number(a),ct);
}
```
The rows are (4096,584,92,12,1), (4096,1170,164,21,3), (4096,585,84,9,3), (4096,0,0,0,0), (4096,584,92,12,1), (4096,1171,164,26,5), (4096,585,84,13,1), (4096,0,0,0,0). Same residue class controls the density, not exact finite counts.
