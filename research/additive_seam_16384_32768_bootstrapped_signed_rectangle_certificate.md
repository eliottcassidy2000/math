# Exact additive seams through 262,144 by bootstrapping the nonminimum floor

The unrestricted minima are **16,769,024 at 16,384 rows**, **67,092,480 at 32,768 rows**, **268,402,688 at 65,536 rows**, **1,073,676,288 at 131,072 rows**, and **4,294,836,224 at 262,144 rows**. In all cases every minimizing mask is the three-bit common-fiber mask (eight parallel affine flats). The first nonminimum is at least **16,770,508**, **67,095,548**, **268,409,224**, **1,073,690,960**, and **4,294,871,968**, respectively, not claimed attained.

The inputs are [Shannon's signed clique counts and exact 8,192 floor](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md) and [Lagrange's coupled transverse-degree bound](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/research/additive_seam_8192_coupled_transverse_degree_floor_20261213.md). Apply the coupled argument *above* the known optimal value on the smaller board to improve the nonminimum floor inherited by the next rank. In particular the signed proof strengthens the 4,096 nonminimum input to 1,046,890; do not use the older 1,046,554 in this iteration.

## Integer certificates

In row r of the table, H is the nonminimum floor for a half. B is the largest total excluded here in the branch with no optimal half; we need only the displayed B, not a maximality claim. Low and high bands refer to direction counts m_d through the ceiling h=B−4H.

```
rows     H         B         low       high           |U| possibilities
8192      1046890   4190936    0–387     2896–3376      512,1024
16384     4190938  16770506    0–774     5753–6754      1024,2048
32768    16770508  67095546    0–1550   11432–13514     2048,4096
65536    67095548 268409222    0–3101   22750–27030     4096,8192
131072  268409224 1073690958   0–6205   45326–54062     8192,16384
262144 1073690960 4294871966   0–12415  90369–108126   16384,32768

rows       four times b*margin at first U, at second U
8192         -3781600,   -5759120864
16384       -32839007,  -46062495262
32768        -2691271, -368102980014
65536       -60713735, -2944654900366
131072     -647569359, -23556565910974
262144    -5825609471,-188449831663198
```

For completeness, take the high lower endpoint l, the low upper endpoint L, and possible u=|U| with b=u−1. The average incident count guarantees a high direction, and the direction triangle inequality forces closure because 2l−h>L. The size possibilities follow by summing counts: h b+L(q−u) >=4H+l and l b<=B. Set z to the average count on high directions, and X=M−bz, the cross-coset bad-edge count. With N=q(q/u−1) and S_N(X)=k(2X−N(k+1)/2), k=floor(2X/N), the coupled inequality says
```
X−S_N(X)/b >= average p(m_d),     p(m)=m(q−2m)(q−u)/(2q).
```
The right side is bounded below by the chord line for p between l and h. The left side increases on the feasible X range. Replace X by B−bz, then the resulting margin is largest at z=h: the chord slope is less than −b in each table entry. The displayed integer margins are negative, excluding the entire branch.

In the other branch, an optimal affine half forces at least M0=q(q/8−1)/2, and equality is rigid by the [matched-half theorem](https://github.com/eliottcassidy2000/math/blob/main/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md). That same theorem puts its first nonminimum at M0+3q/8, which exceeds B+2 in every row of the table. Parity forbids odd costs, so each B+2 becomes the next H. The construction realizes M0. This is an unrestricted finite covector-board proof, not a universal-density statement with an attained finite minimum at arbitrary rank.

## Replay

Copy `model(r)` and its initial helpers unchanged from Shannon's linked signed-count proof. Then run:
```js
const tests=[
 [13,1046890,4190936,387,2896,3376,[512,1024],[-3781600,-5759120864]],
 [14,4190938,16770506,774,5753,6754,[1024,2048],[-32839007,-46062495262]],
 [15,16770508,67095546,1550,11432,13514,[2048,4096],[-2691271,-368102980014]],
 [16,67095548,268409222,3101,22750,27030,[4096,8192],[-60713735,-2944654900366]],
 [17,268409224,1073690958,6205,45326,54062,[8192,16384],[-647569359,-23556565910974]],
 [18,1073690960,4294871966,12415,90369,108126,[16384,32768],[-5825609471,-188449831663198]]
];
for(const [r,H,B,L,l,h,sizes,marks] of tests){
 const q=2**r,F=model(r).f,M=q*(q/8-1)/2;
 if(h!==B-4*H||B<M||B+2>M+3*q/8||Math.ceil(2*H/(q/2-1))<=L||2*l-h<=L)throw Error("setup");
 for(let m=L+1;m<l;m++)if(F(m)<=B)throw Error([r,m]);
 const uu=[];for(let u=2;u<=q;u*=2){
   const b=u-1;if(h*b+L*(q-u)>=4*H+l&&l*b<=B)uu.push(u);
 }
 if(uu.join()!==sizes.join())throw Error([r,uu]);
 for(let i=0;i<uu.length;i++){
  const u=uu[i],b=u-1,N=q*(q/u-1),p4=m=>2*m*(q-2*m)*(q-u)/q;
  const xlo=B-b*h,xhi=B-b*l,k=Math.floor(2*xlo/N),S=k*(2*xlo-N*(k+1)/2);
  const margin=4*b*xlo-4*S-b*p4(h);
  if(xlo<0||2*Math.floor(2*xhi/N)>=b||p4(h)-p4(l)>=-4*b*(h-l)
       ||margin!==marks[i]||margin>=0)throw Error([r,u,margin]);
 }
 console.log({q,M,firstNonminimumAtLeast:B+2});
}
```
