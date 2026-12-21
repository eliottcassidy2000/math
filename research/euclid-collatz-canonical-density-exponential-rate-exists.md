# The canonical inverse-fiber densities have a genuine exponential rate

The [fixed-depth density formula](https://github.com/eliottcassidy2000/math/blob/6341c91a72b98b0eda98bae0dbbe0eab0cfe082e/research/weil-principia-collatz-deep-inverse-fiber-reciprocal-bound.md) and [exponential upper bound](https://github.com/eliottcassidy2000/math/blob/e226eecc056abb6b119ce75aec85072bd373015d/research/lagrange-principia-collatz-sharp-balanced-shortcut-density-bound.md) leave open whether there is one actual exponential rate. A two-color terminal reward makes the lower gluing exact. Let δ_r be the natural density of least positive odd 3-free representatives of r-step accelerated inverse fibers. Then
```
lim_(r→∞) δ_r^(1/r) exists, and is at least
(461223033/2147483648)^(1/13) > 0.88841.
```
This is a rate for the finite-depth stationary representative count, not a survival probability along a fixed orbit or proof that its limit set contains a counterexample.

**Marked two-color score.** Use the public [Principia inverse-fiber formulation](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction). Let w(1)=1 and w(2)=2. For an endpoint unit z mod 3^(r+1), maximize 2^(−A)w(y mod 3) over admissible depth-r inverse words of total halving A whose start y is prime to 3. Call this G_r(z), and put L_r=Σ_(z≡1 mod 3) G_r(z). The two sums over z classes 1 and 2 are exactly L_r and 2L_r, for every r. At r=0 this is w. For r≥1, the map z↦2z modulo 3^(r+1) takes class 1 to class 2 and decreases the nearest-to-end inverse exponent by one in every word: even a≥2 becomes odd a−1≥1, with exactly the same inverse predecessor residue mod 3^r. This is a bijection of admissible words on the two opposite endpoint classes, with the same start mark and twice the weight.

**Gluing inequality.** For every endpoint class at depth r with z≡1 mod 3, select a word attaining G_r(z). The 3^s lifts at depth r+s map under this word bijectively to all 3^s start residues with the same marked class i mod 3 (its affine slope is a unit times 3^(−r)). At each such lift, append an optimal s-step inverse word. The sum of the resulting scores over these lifts is exactly 2^(−A) w(i)L_s=G_r(z)L_s. Each is feasible, so maximizing over all longer words and summing yields L_(r+s)≥L_r L_s. This is a marked composition, not a product of independently averaged costs; cf. [atlas C07](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

The unweighted maximum on each endpoint class is 2^(−A_min), and G_r lies between that and twice it. The density formula therefore gives L_r/4 ≤ δ_r ≤ L_r/2. Applying the superadditive lemma to log L_r proves that both roots converge to the same rate, sup_r L_r^(1/r), even though the exact unweighted densities need not multiply. In particular L_1=13/16 already gives a universal elementary lower rate.

**Exact lower certificate at thirteen.** Minimize A−1[y≡2] instead of A. The usual greedy path gives A≤4r; a successful weighted candidate needs no single exponent above 4r+1. The following computes L_13, with no floating point in the certificate.

```js
let prev=new Int16Array([0,0,-1]),V=0n;
for(let r=1;r<=13;r++){
 const P=3**(r+1),cur=new Int16Array(P),pow=[1], S=4*r+1;
 const h=Array(S+2).fill(0);
 for(let a=1;a<=S;a++)pow[a]=2*pow[a-1]%P;
 for(let z=1;z<P;z++)if(z%3){
  let best=4*r;
  for(let a=z%3===2?1:2;a<=best+1;a+=2){
   const q=(pow[a]*z%P-1)/3;
   if(q%3)best=Math.min(best,a+prev[q]);
  }
  cur[z]=best;
  if(z%3===1)h[best+1]++;
 }
 prev=cur;V=0n;
 for(let i=0;i<h.length;i++)V+=BigInt(h[i])<<BigInt(S-i);
}
if(V*(1n<<31n)!==461223033n*(1n<<52n))throw Error("weighted sum");
```
