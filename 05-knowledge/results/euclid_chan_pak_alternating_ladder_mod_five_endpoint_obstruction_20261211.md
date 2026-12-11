# A genuine modulus-five obstruction on the alternating physical +2 ladder

December 11, 2026. The [alternating unit-width ladder](https://github.com/eliottcassidy2000/math/blob/795c0a0ede2b68fe1a6945ae8e99a21c250e6b82/05-knowledge/results/euclid_chan_pak_unbounded_alternating_port_unsigned_selector_20261211.md) programs every joint dyadic/ternary residue in each parity of its length. Adding a single factor 5 changes the question: a fixed endpoint has exact missing progressions, whereas choosing which endpoint to use restores full joint coverage.

**Theorem.** For every d≥2 and a≥1, the lower Hamilton count ranges over precisely the odd classes modulo 2^d 3^a 5 whose reduction modulo 20 is not 5 or 19. The upper count ranges over precisely the odd classes whose reduction modulo 20 is not 1 or 7. In particular either endpoint is necessary for some prescriptions, but their union is full. These support statements hold with arbitrarily large ladder orders.

## Two ten-step tables

Write the two lower counts H_e(k), H_o(k), with 2k or 2k+1 extra ports. Their established formulas give the following lower counts modulo 5 at k mod 10:
       
    even extra length: 4 0 2 3 3 0 3 0 3 2
    odd extra length:  1 1 0 3 0 3 3 4 1 4

For a finite exact certificate, use common denominators L_e=330750, L_o=36750. Both have v₅(L)=3. The numerator L H has period dividing 1250 modulo 625: the bases 4,9,16 are units of orders dividing 250 modulo 625 (4²,9²,16 are 1 mod 5), and the factor k has period 625. Evaluate that full period, divide the numerator residue by 125 and multiply by (L/125)^(-1) mod 5; the replay reduces both to the listed ten-step tables. No period inference from a bounded sample is used.

The [dyadic clock](https://github.com/eliottcassidy2000/math/blob/795c0a0ede2b68fe1a6945ae8e99a21c250e6b82/05-knowledge/results/euclid_chan_pak_unbounded_alternating_port_unsigned_selector_20261211.md) fixes k parity from H modulo 4 for k≥1: the even-extra branch gives 1 or 3 at even or odd k, respectively; the odd-extra branch gives 3 or 1. Pair each parity with the corresponding five entries in the modulo-5 table. This gives precisely

    even branch modulo 20: {3,7,9,13,15,17}
    odd branch modulo 20:  {1,3,9,11,13,15}.

At k=0 the actual lower counts 3129 and 11141 give 9 and 1, already in the union. Thus 5 and 19 are globally excluded at the lower endpoint of this alternating family.

Conversely, take any odd target modulo 2^d3^a5 with permitted reduction. Choose a witnessing branch and parity from this list. First select k modulo 2^(d−1) using the dyadic clock. Then choose any of the allowed k modulo 5 from the table at that same parity. Finally choose k modulo 3^a on the [odd ternary branch](https://github.com/eliottcassidy2000/math/blob/e3d8b17c904bac9772a68608eb408e10d6b326b8/05-knowledge/results/euclid_chan_pak_alternating_ladder_joint_dyadic_ternary_selector_20261211.md), or modulo 3^(a+1) on one of the [three even ternary sheets](https://github.com/eliottcassidy2000/math/blob/2aa7a689ec228d00a8290ac9d927d628a9b8d66c/05-knowledge/results/euclid_chan_pak_even_ladder_three_sheet_ternary_selector_20261211.md). Those moduli are pairwise coprime, so CRT supplies arbitrarily large indices. Upper counts are lower counts plus 2, moving the two missing classes from {5,19} to {7,1}. The simultaneous pair itself, of course, cannot be prescribed independently.

This is neither an obstruction to Chan–Pak in other tournament families nor a claim about higher powers of 5.

## Exact replay

```js
const verify=()=>{
const D=[[[-385,54],[-22,9],[478432,3375],[8768,225],[18249057,12250],[21384,175],[73728,49]],[[-445,6],[-10,1],[331066,375],[4284,25],[66378969,12250],[59928,175],[240768,49]]];
const expect=[[4,0,2,3,3,0,3,0,3,2],[1,1,0,3,0,3,3,4,1,4]];
const mod=(a,m)=>(a%m+m)%m;
for(let s=0;s<2;s++){
const L=s?36750n:330750n, u=L/125n, U=s?4n:1n;let x=1n,y=1n,z=1n;
for(let k=0;k<1250;k++){
const K=BigInt(k),f=[1n,K,x,K*x,y,K*y,z];
const n=mod(D[s].reduce((v,[a,b],i)=>v+BigInt(a)*(L/BigInt(b))*f[i],0n),625n);
if(n%125n||mod(U*n/125n,5n)!==BigInt(expect[s][k%10]))throw Error([s,k]);
x=x*4n%625n;y=y*9n%625n;z=z*16n%625n;
}
if(x!==1n||y!==1n||z!==1n||1250%625||mod(U*u,5n)!==1n)throw Error("period");
}
return 2500;
};
if(verify()!==2500)throw Error("unexpected count");
```
