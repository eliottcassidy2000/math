# The wider near-dyadic band needs a second edge

**Exact correction and replacement test in the nonnegative pinned-wall model.** The low-height localization of [the wider-band edge note](https://github.com/eliottcassidy2000/math/blob/1d2fa68c07547347eed52cca4c3f578fc0a81c69/research/gilbreath_right_edge_excess_linear_band_two_spectra_20261215.md) works, but its exclusion of the exterior left edge does not: two maximal adjacent parents are equal, so a subtraction is legal and can have positive charge. For the two-inner color the outer left leaf is zero and the exclusion is valid. For the single-inner color one additional level-two subtraction can fit both parental budgets.

## Exact witness inside the wider band

Take k=13, r=25, E=r−k=12, so M=8167. The wider-band cutoff is H=7, and 2(k+2−H)=16>E. Put a single zero at paired leaf 13, all other leaves equal to two. Use plus everywhere except at the left edge of B in column 2 (paired offset 1) and at the right edge of B in column 5. These give

    A = B = 16,334 = 2M.

The extra B half-defect is 2 on the left and 10 on the right. The left gate costs 2(k−1)=24 in A, where the initial leaf defect is 1, so the A bound is met exactly. With only the right edge, excess 12 is absent, as also follows from the [narrow-band binary block formula](https://github.com/eliottcassidy2000/math/blob/1ddb50bc2a733d1a7da6d136ba5b43021b41f900/research/gilbreath_near_dyadic_full_color_count_binary_carry_20261215.md). This is precisely the supposed excluded single-inner color. Taking A−B or A+B in the next corner gives 0 or 32,668, a pair of true residue aliases with the pinned wall.

## Repaired criterion

Let k≥9 be odd, E≥2 even, r=k+E<min(2^(k−1),binom(k,2)), and let H be the first h≥3 satisfying 2^(h−1)>2h+3E. Assume k≥H and 2(k+2−H)>E. Use flags a,b,c,d at leaves 0,1,k,k+1. The four colors with c=0 are always attainable (the two exterior/simple families with either a). Define the binary set T={8n−2 popcount(n): n≥0}.

- **Single-inner color** c=1,b=d=0: for each a, it is attainable iff E∈T+{0,2,4}, **or both** E≥k−1+a and E−2∈T+{0,2,4}.
- **Double-inner color** c=1,b=d=1: for each a, it is attainable iff E∈T+{2,4}, unchanged from the narrow band.

Here E always means excess above k; the B budget above the all-plus value is E−2 in the double-inner case. No other parity colors pass the first-column screen in this parameter range.

**Proof.** Use the wider band's correct high/interior exclusions: an ancestor in column h−1 has initial half-defect at most h and inherited extra at most E, so a nonzero subtraction at h≥H costs more than E; an interior gate at h<H has multiplicity at least k+2−H and a nonzero subtracted height at least 2. These bounds are for B. At low heights the inward cone of the left edge misses the last two leaves on the right. Its right parent is maximal, since the positive interior charges are already excluded. With b=1, the left exterior is strictly smaller and cannot make a positive subtraction. With b=0, at the first positive left subtraction in column j both parents are maximal and the A charge is 2^(j−1)(k+1−j). For j≥3 this is at least 4(k−2)>r in our band (the function is nondecreasing through the permitted j<H≤k). Hence only column 2 is available, and only when a+1+2(k−1)≤r, i.e. E≥k−1+a. After this subtraction the left exterior is strictly smaller, so there is no second positive subtraction. The charge in B is exactly two.

The optional left gate cannot reach the low right exterior: its support contains the first leaf of B, which the right-edge subcone does not meet for h<H≤k. Thus the right recurrence is the one in the narrow-band note. The reflected sets give states T+{0,2,4} for d=0 and T+{1,3} for d=1; no target ≤E needs a reflection at h≥H, since the first new value there is at least 2^(h−2)−2>E. With the left gate absent or present in the single-inner case the required right state is respectively E or E−2; in the double-inner case it is E−1 and the left gate is impossible. Every listed construction keeps the other gates at plus; A is charged only as specified. This proves necessity and sufficiency.

This is a correction about overlapping budgets, not prime statistics. If E<k−1, the extra clause never enters and the original binary block pattern still gives the full count.

## Witness replay

~~~js
const k=13,r=25;
let row=Array(k+2).fill(2n); row[k]=0n;
for(let j=2;j<=k+1;j++){
  row=row.slice(1).map((x,i)=>{
    const minus=(j===2&&i===1)||(j===5&&i===row.length-2);
    const y=minus?row[i]-x:row[i]+x;
    if(y<0n)throw Error("illegal subtraction");
    return y;
  });
}
const B=(1n<<BigInt(k+1))-2n*BigInt(r);
if(row[0]!==B||row[1]!==B)throw Error("wrong parents");
console.log(row.map(String)); // 16334, 16334
~~~
