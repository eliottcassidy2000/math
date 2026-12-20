# The two Collatz coincidence seams: exact counting clock and extended descent

The [rotating-cut source](https://github.com/pml777/collatz-cycle-bound/blob/8a52c111209fc8af79cc27784ad9edc4ef925fd7/paper/grid_bound.tex) defines the integer cuts. [Shannon's determinant restriction](https://github.com/eliottcassidy2000/math/blob/9485e27e969d7e119da0468e252852e48684a858/research/shannon-collatz-three-rotating-cuts-ordered-slip-coincidence-height.md) identifies the two seams for the shortest candidate, and [Weil's scalar interval reduction and boundary audit](https://github.com/eliottcassidy2000/math/blob/6cb58e8027619a80d54d86906d654f227b153875/research/weil-collatz-coincidence-sweep-boundary-and-scalar-intervals.md) identifies their exact two-row candidates. The reduction concerns simultaneous coarse and medium slip, not noncoincident steps or every prospective cycle.

## The counts have an exact shared rounding clock

Put D=2^71, W=2^52, a=35237446333021 and b=46987572391422 as in the scalar interval reduction. At level l≥1, r=3^l, the determinant-zero interval starts at rD and has length N0; the determinant-one interval ends at 2rD−1 and has length N1. Explicitly

    N0 = floor(r a/(6W) + 1/2),
    N1 = floor(r b/(4W) + 1/4).

The first equation includes the left endpoint rD. In the second, Weil's numerator has a minus one for the strict bound, but r b + W cannot be a multiple of 4W: it has valuation exactly 1. Thus it gives this same floor. The counts agree with Weil's all-label totals through level 17, including the 1+2 witnesses at level 6.

Subtract their growing terms r a/(6W) and r b/(4W). Each remaining rounding sequence has **least period 2^51**. Indeed, the growing terms are 3^(l−1)a/(2W) and 3^l(b/2)/(2W); both coefficients a and b/2 are odd. Repeating the error after P positions is equivalent to equality of the relevant fractional parts, because the counts are integers and the rounding phase is fixed. Thus the necessary and sufficient condition is 3^P≡1 mod 2^53. For even P, v₂(3^P−1)=v₂(P)+2, and for odd P it is 1. This provides a shared arithmetic register in place of independent floating-point interval approximations. The exact one-step defects N(l+1)−3N(l) are in {-1,0,1} for the first seam and {-1,0,1,2} for the second: if f is the fractional part just before flooring and θ is the rounding offset, the defect is floor(3f−2θ). This clock concerns *candidate counts*, not trajectory periodicity.

The cycle constraint and the descent test remain separate, as in the [marked multiplication-table first crossings](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) and [named BSD kernel audit](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md): agreeing on the aggregate number of eligible states is not a certificate on the individual states.

## Exact descent extension

| Source level | Determinant-zero labels | Determinant-one labels | First seam: steps at most | Second seam: steps at most |
|---:|---:|---:|---:|---:|
| 18 | 505,215 | 1,010,522 | 480 | 540 |
| 19 | 1,515,644 | 3,031,566 | 588 | 540 |
| 20 | 4,546,932 | 9,094,699 | 624 | 552 |

The replay uses a 12-step affine table. If x=2^12 y+j with 0≤j<2^12, then T^12(x)=3^o y+T^12(j), where o is the number of odd steps in the first 12 steps starting at j. For step t<12 the accumulated difference is a multiple of 2^(12−t), so the parity words agree. A block endpoint below D proves descent even if the first hit occurred earlier; the times below are upper bounds, not claimed exact first hits. Level 0 is empty by the original replay. Combining with Weil's 757,864 labels through level 17 gives 20,462,442 labels. Higher levels and noncoincident slips remain open.

```js
const W=1n<<52n,D=1n<<71n;
const b=12n,P=1n<<b,M=P-1n;
const aa=[],bb=[];
for(let j=0n;j<P;j++){
 let z=j,k=0n;
 for(let t=0n;t<b;t++)if(z&1n){z=(3n*z+1n)>>1n;k++;}else z>>=1n;
 aa.push(3n**k);bb.push(z);
}
function jump(x){const j=Number(x&M);return aa[j]*(x>>b)+bb[j];}
const expected=[[18,505215,1010522,480,540],[19,1515644,3031566,588,540],[20,4546932,9094699,624,552]];
for(let l=18n;l<=20n;l++){
 const r=3n**l, ns=[(r*35237446333021n+3n*W)/(6n*W),
                    (r*46987572391422n+W-1n)/(4n*W)];
 const starts=[D*r,2n*D*r-ns[1]],out=[];
 for(let i=0;i<2;i++){
  let max=0;
  for(let j=starts[i],end=j+ns[i];j<end;j++){
   let x=j,k=0;
   while(x>=D&&k<2048){x=jump(x);k++;}
   if(x>=D)throw Error(String(j));
   if(k>max)max=k;
  }
  out.push(max*Number(b));
 }
 const row=[Number(l),...ns.map(Number),...out];
 if(row.join()!==expected[Number(l)-18].join())throw Error(row);
 console.log(row);
}
```
