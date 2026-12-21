# The Sierpiński triangle has a joint clock its three linear shadows miss

The starting points are the [abstract marked-register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2430e8d915adfb9c5af918bc0c322303adcd490c/abstract-concepts/moore-petersen-fermat-pollock-sierpinski-marked-register.md) and the [Selfridge-clock Fourier note](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/05-knowledge/results/nim39_fraction_dynamics_20261210/SIERPINSKI-CLOCK-78557.md). That note reads only the row index. The [Helson correlation preprint](https://hexagonmath.org/pdf/2612.04686v1) prompted the question of what survives when one retains several scalar shadows but loses their joint interaction. This is a different, finite model, not a use or verification of the Helson theorem.

Write a=j and b=n−j for a live Pascal cell; Lucas's test gives a&b=0. With h binary places the digit choices are independently (0,0),(1,0),(0,1). For the Selfridge modulus 36, retain the low two bits of both a,b exactly. There are nine allowed low assignments. Conditional on any one, the remaining high parts x,y modulo 9 have a common law μ_s for h=2+6s. In particular the actual row residue modulo 36 is the low sum a_lo+b_lo, plus 4(x+y mod 9); there is no carry from the low sum.

Let ν_s be the common law of x,y,x+y (cyclic change of the three labels: the law of x+y is also that of −x over a complete six-bit block, since the block traverses all units modulo 9). Define the unique additive reconstruction with the correct three shadows by

    A_s(x,y) = [ν_s(x)+ν_s(y)+ν_s(x+y)]/9 − 2/81.

For every s≥1 this is a nonnegative probability law. Its exact TV error is

    TV(μ_s,A_s) = (2/3)(9/729)^s + (4/3)(3/729)^s.

Thus all seven row-index divisibility tests in Selfridge's certificate have the correct law after reconstruction, even conditioned on the low assignment. The joint live-cell law is nevertheless different. The fixed test x=y=0 already sees a positive discrepancy (18·9^s+36·3^s)/729^s/81. This does not certify any new Sierpiński multiplier, and gives no statement about actual prime adjacency.

## Exact spectrum and reconstruction

Let ζ be a primitive ninth root. The unnormalized Fourier multiplier at character (i,j) across one six-bit block is

    ∏_(d∈{1,2,4,8,7,5}) (1+ζ^(di)+ζ^(dj)).

Its possible values and counts are 729 (1), 57 (18), 27 (6), 9 (18), 3 (36), and 0 (2). The modes 57 and 27 are precisely the nonconstant characters on the three shadow lines i=0, j=0, i=j. Along the shadow lines the multipliers are 57 on primitive ninth characters and 27 on nontrivial characters of order three. Therefore 9ν_s(t)=1+(57/729)^s c_9(t)+(27/729)^s c_3(t), with Ramanujan sums c_9∈{6,−3,0}, c_3∈{2,−1}. In particular each relative deviation from 1 is at least −3(57/729)^s. That ensures A_s≥0 for s≥1. Summation confirms its three marginals, and its support in Fourier space shows uniqueness among additive reconstructions.

For the mixed modes let R_λ(x,y) be the sum of inverse characters with multiplier λ. The exact joint table is

| R_9 | R_3 | Number of sites |
|---:|---:|---:|
|18|36|1|
|18|−18|2|
|−9|0|6|
|0|−6|18|
|0|0|18|
|0|3|36|

The 9-modes are the 18 pairs of units with i+j divisible by 3. Their character sums are 18 on the three diagonal pairs of multiples of 3, −9 on the six off-diagonal pairs of multiples of 3, and zero elsewhere. The 3-modes give the second column. The remaining mixed eigenvalue is zero and vanishes after the first block. In the two entries 18,−18 the term of size 9^s is strictly larger than the subtractive 3^s term, so exact absolute summation gives the formula above, not just its leading exponent.

## Integer replay

The norm polynomial and each grouped inverse sum are invariant under multiplication by units modulo nine. Thus the coefficients on each exponent orbit are constant. At ζ the unit-orbit sum is 0 and the {3,6} orbit sum is −1: any such polynomial evaluates to coefficient[0]−coefficient[3]. The following uses no floating point.

~~~js
const R=Array.from({length:9},(_,i)=>i), U=[1,2,4,8,7,5], m=x=>(x%9+9)%9;
const val=p=>{
 if(!U.every(i=>p[i]===p[1])||p[3]!==p[6])throw Error("not invariant");
 return p[0]-p[3];
};
const pairs=R.flatMap(i=>R.map(j=>[i,j]));
const F=pairs.map(([i,j])=>{
 let p=R.map(k=>+(k===0));
 for(const d of U)p=R.map(k=>p[k]+p[m(k-d*i)]+p[m(k-d*j)]);
 const v=val(p), expected=!i&&!j?729:(!i||!j||i===j)?
   ((i||j)%3?57:27):(!(i%3)&&!(j%3))?0:
   (i%3&&j%3&&(i+j)%3===0)?9:3;
 if(v!==expected)throw Error("wrong spectrum"); return v;
});
const tab={};
for(const [x,y] of pairs){
 const sums=[9,3].map(v=>{
 const p=R.map(()=>0);
 pairs.forEach(([i,j],k)=>{if(F[k]===v)p[m(-i*x-j*y)]++});return val(p);
 });
 const k=sums.join(",");tab[k]=(tab[k]??0)+1;
}
if(JSON.stringify(tab)!==JSON.stringify({
 "18,36":1,"0,-6":18,"-9,0":6,"0,0":18,"0,3":36,"18,-18":2
}))throw Error("mixed table");
~~~
