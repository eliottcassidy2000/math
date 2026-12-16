# A finite-wheel orange tape need not keep a single column orange: exact window

Kaczynski's [punctured-unit construction](https://github.com/eliottcassidy2000/math/blob/1b4bb19878c4a2635b8e2360d0a5d29534bebd07/research/gilbreath-any-finite-wheel-persistent-orange-by-unit-puncture.md) makes some cell orange in every positive-depth row. That statement does not mark a single column. Here is a sharp fixed-column theorem for its binary witness, including a two-letter family where the witness is the *actual* hot/zero distinction.

Write the cyclic half-gap tape as twice an integer word, reduce the underlying integer word mod 2, and write S for the shift taking cell i to cell i+1. Absolute difference reduces to D=I+S over F_2. Let L be the cyclic length, h=2^{v_2(L)}, s≥0 a depth, and d=L-min(s,h). Starting at depth s, the first d parity readings in any one fixed column can be prescribed arbitrarily. The longest initial run of 1s in that column is exactly d. If L is odd, all positive-depth starting points have d=L−1. If L is a power of two, every parity cell vanishes by depth L. For even lengths not powers of two, the late-depth cutoff is L−h, not L−1.

**Proof.** S on the cyclic word space has cyclic vector and minimal polynomial X^L−1. Hence D has cyclic minimal polynomial P(X)=(X+1)^L+1, with X-adic valuation h (factor L=hL_odd in characteristic two). The image of D^s has dimension d and minimal polynomial Q=P/X^{min(s,h)}. Since Q(1)=1, its degree-d recurrence cannot have d+1 successive output ones. To see sharpness and not just a cutoff, take the map from im D^s to the first d designated column reads. If all d are zero, the recurrence forces all later reads zero. The first L reads also determine *all* L current cells: (D^t w)_0 is the triangular binomial sum of w_0,...,w_t with coefficient 1 on w_t for 0≤t<L. Thus the map is injective, and by dimension is onto. The all-ones d-bit choice attains the cutoff. If d=0 the image is already zero.

**Actual half-gap realization on any fixed odd wheel W.** Lift the starting binary word with integer letters W (odd) and 2W (even), and take twice those letters as half-gaps. Their full differences are multiples of W (in fact multiples of 4W), so labels starting at an odd unit retain one common wheel phase through every period. After the first difference the half-gap values are exactly in {0,2W}, and subsequent values stay in this alphabet; label 2W corresponds exactly to parity 1 in the divided alphabet. Thus for s≥1 the same formula gives the sharp number of consecutive *actual* nonzero cells at the marked column within this two-letter model. At a zero parity read for a general tape, an even nonzero value might remain; this distinction is essential. Admissible labels are not necessarily prime, skipped labels are not necessarily composite, and no bound on the prime wall is asserted.

The transfer from [the shared first-hit Collatz replay](https://github.com/eliottcassidy2000/math/blob/e46ac398dd758ac111d1d4447259359d557f269b/research/heraclitus_collatz_third_join_exclusion_75_shared_branch_bank.md) is to keep the actual boundary address through a recurrence, rather than asking separately whether each row has a witness. Here the boundary reads form a full observable register up to exactly d bits.

Replay (JS; 18,276 distinct state/depth pairs for all L=1..12 and s=0..h+2):
```js
for(let L=1,count=0;L<=12;L++){
 let h=L&-L,N=1<<L,D=x=>x^((x>>>1)|((x&1)<<(L-1)));
 let A=Array.from({length:N},(_,x)=>x);
 for(let s=0;s<=h+2;s++,A=A.map(D)){
  let d=L-Math.min(s,h), S=new Set;
  for(let x of new Set(A)){
   let bits=0;for(let t=0;t<=d;t++,x=D(x))bits|=(x&1)<<t;
   let m=(1<<d)-1, y=bits&m;
   if(y===m && (bits>>d))throw Error("streak too long");
   S.add(y);count++;
  }
  if(S.size!==1<<d)throw Error("missing prescribed prefix");
 }
 if(L===12)console.log(count);
}
```
