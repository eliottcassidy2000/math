# A right-clear Rule 30 damage front has a dyadic phase

2026-12-11. **PROVED for the sparse high/low endpoint coupling.** This extends [Kaczynski's Poisson background marks](kaczynski_rule30_endpoint_poisson_background_marks_20261211.md) and the [two-seed versus three-seed difference](kaczynski_rule30_endpoint_second_coefficient_two_and_three_seeds_20261211.md). Requiring an empty full cone is unnecessary if only the advancing right edge of the discrepancy is read.

Let q=λ/t for fixed λ>0. In a window of order t², external adjacent defect pairs mark possible damage centers. Align a center's first updated low and high rows so the corresponding clean seed pair is 011 and 111 on sites 0,1,2. In the right-moving frame use F(x)_i=x_i XOR (x_(i+1) OR x_(i+2)). For w=w(t)≥1 with w=o(t), retain only pair centers with no additional defects on the input interval corresponding to original defect sites −w through 2t+1 relative to the pair center (the one-site extensions cover the first update). The retained locations on the t² scale converge to a Poisson process of intensity λ² exp(−2λ). At every retained location the damage read on sites 0,−1,…,−w+1 is exactly the w-bit difference between the clean seeds at time t. The rest of the cone can contain defects. By comparison, requiring the entire background cone to be empty gives intensity λ² exp(−4λ).

Indeed the F^t update on those w positions reads only sites −w+1 through 2t. The absent-defect condition for the original input therefore forces both coupled words to equal the corresponding clean seed words on that dependency interval. Conditional on the named pair, the extra condition has probability (1−q)^(2t+w+O(1))→exp(−2λ). The disjoint-window factorial moment proof for the full background law applies with these shorter windows: close disjoint pairs occupy an O(1/t) fraction of tuples, and overlapping adjacent pairs give O(t^(j−s)) for s pairs in j connected components. This proves the stated thinning and leaves the allowed background to the left unrestricted. We do not make an iid assertion about the discrepancy bits.

## The front is periodic at every width, with unbounded periods

For the clean pair let D_w(t) be the w-bit observed difference. The joint evolution of the two tapes on sites −w+1 through 2 is a finite triangular permutation: each new bit is its old bit XOR a function of the bits strictly to its right. The rightmost bit is fixed. By induction a permutation of this form on k bits has order dividing 2^(k−1): after a power fixing all but the leftmost bit, at most one toggle of that bit remains. Thus D_w is exactly periodic, with a least period P_w that is a power of two and divides 2^(w+1). The periods are nested under projection to smaller widths.

They are unbounded. In the moving frame the unperturbed seed 011 has no support strictly left of 1−2t, and 111 has a 1 at −2t and no support farther left. This follows by induction: the new leftmost output is determined by its unique nonzero rightmost input in its three-site window. Thus at site −2s the difference first appears at time s. For w≥2s+1 its period cannot be ≤s, since that would repeat an earlier zero there. In particular P_w>floor((w−1)/2).

The first two observed bits already show an actual phase distinction: site 0 always differs, while site −1 differs exactly at t=2,3 mod 4. The second seed bit at site 1 alternates, the bit at 2 stays one, and the difference at −1 toggles exactly when the common bit at site 1 is zero. Consequently the Poisson process with this two-bit mark has different subsequential laws for t=0 and t=2 mod 4, even though its unmarked location law is identical. At fixed width w, subsequences with t fixed mod P_w have the corresponding deterministic mark. Averaging integer times in a long interval instead averages those P_w phases uniformly. For a coherent sequence of phases at all widths, the compatible residue system is exactly a 2-adic integer because the nested powers P_w tend to infinity. This statement concerns the clock of the sequence of reads, not injectivity of an individual phase snapshot.

## Replay

The code computes the full joint return, then minimizes the period of its observed difference. It reports exact power-of-two periods for widths 1 through 26 without extrapolating the finite sequence.

```js
const expected=[1,4,8,8,16,32,32,64,64,64,64,64,64,128,256,256,256,256,256,256,256,256,512,1024,1024,2048];
const F=x=>x^(x>>1n|x>>2n);
for(let w=1;w<=26;w++){
  const b=BigInt(w-1),U=6n<<b,V=7n<<b,mask=(1n<<BigInt(w))-1n,S=[];
  let u=U,v=V;
  do {S.push((u^v)&mask);u=F(u);v=F(v)}while(u!==U||v!==V);
  let m=S.length;
  while(m>1&&S.slice(m/2,m).every((x,i)=>x===S[i]))m/=2;
  if(m!==expected[w-1] || m<=Math.floor((w-1)/2))throw Error([w,m]);
}
```
