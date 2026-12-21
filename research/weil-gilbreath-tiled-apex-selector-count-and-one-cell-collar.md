# Exact tiled apex selector and the price of appending one zero

Tile r copies of `0?1` in the [fixed-slope candidate board](https://github.com/eliottcassidy2000/math/blob/7a6bb6b47c2e3cf87b66a64d9eae52712811fc89/research/weil-gilbreath-tiled-meeting-fibres-exact-active-prime-cutoff.md). Each ? is one independently chosen meeting edge. At the literal bulk apex, the number of surviving choices has a binomial-digit formula. The uncollared apex is insensitive at r=1,3,11,43,..., and **one common appended zero** makes it sensitive at every r. The collar affects only one congruence class of forced primes.

## The actual apex bit

Let D=3r−1 and w=popcount(D). Write the normalized half-offset model as Mi+c b_i, with M>c>0 and binary b. The entries at depth at least three are exactly c times Pascal's binary derivative by [the two-shore literal identity](https://github.com/eliottcassidy2000/math/blob/db5fa3984890bd7da10eb123284102d7ffd04c8d/research/hardy-gilbreath-two-shores-exact-pascal-after-third-row.md). At the terminal cell Lucas retains precisely the raw indices that are binary submasks of D. Indices 0 mod 3 are fixed zero, 2 mod 3 are fixed one, and 1 mod 3 are the selected meeting bits. For r>=2 the literal apex is therefore c times (1 XOR the retained meeting bits). The count of these bits is
```
       (2^w + 2(−1)^w)/3.
```
This vanishes precisely when D is a power of two; since D≡2 mod 3, its exponent must be odd. Equivalently r=(2^(2j+1)+1)/3, giving 1,3,11,43,... . For r=1 the same numeric apex formula also holds by direct evaluation of the two length-three words. If the count is nonzero, exactly half the lifts give 0 and half give c.

To prove the formula, let A and B be the number of set bits of D at even and odd binary positions. A submask contributes a copy of 1 or −1 mod 3 for each selected such bit. With ω a primitive cube root, the count in residue j is
```
    [2^w + 2 cos((A−B−2j)π/3)]/3.
```
Since A−B≡D≡2 mod 3, the j=1 term is as above, and the j=2 count is (2^w−(−1)^w)/3, always odd. This proves the constant 1 in the apex formula.

Now append the same raw 0 to each tape, so the new terminal depth is D'=3r and w'=popcount(D'). The same calculation instead gives
```
    number of live bits = (2^w' − (−1)^w')/3 > 0.
```
The residue-two count is the same and odd, and the appended site is fixed zero. Thus exactly half the choices give either apex for every r, with a **one-cell uniform collar**. No shorter uniform collar can do that because the uncollared exceptional sequence is infinite. This is different from [Lagrange's six-cell Prouhet collar](https://github.com/eliottcassidy2000/math/blob/f0e4b8148df7ce346cc863361ece74d1c0c906d0/research/lagrange-gilbreath-prouhet-six-cell-apex-collar.md): it concerns sensitivity of a whole fibre, not two particular moment-matched tapes differing at every intermediate row. The literal terminal cell in the actual uncollared nine-prime examples from the tiled scan is always 1 in unit half-offsets, since r=3.

## Exact extra wheel cost of the collar

At an active q>=5 divide the scaled offset union by 3M as before (first divide by c, or assume c=1). Its four interval starts are 0,a,b,a+b with a=1/3, b=(1+M^−1)/3; the new cell adds the singleton residue r. The two mandatory intervals start at 0,a. The choice M=−1 collapses the other two to this pair; hence a slope not divisible by q is possible iff those two intervals plus the singleton still omit a residue.

If q≡1 mod 3, write q=3s+1; a=2s+1. At r=2s the two intervals miss exactly the class 2s, and the appended cell fills it. Below that r there were at least two uncovered classes. If q≡2, write q=3s+2; a=s+1. The critical predecessor is r=2s, and the singleton r is already inside the second interval. At smaller r it cannot remove every hole. The sharp forced-prime conditions after appending 0 are therefore
```
    q | M forced iff r >= (2q−2)/3   when q≡1 mod 3,
                      r >= (2q−1)/3   when q≡2 mod 3.
```
This is at unit scale (or after normalizing the slope by c at primes not dividing c); primes dividing c instead have a collapsed two-shore separation. At q=3 the new offset is zero mod 3 and the former condition is unchanged. Admissibility is not prime realization; the many variants are still only conditional on Dickson beyond the verified small blocks.

## A dyadic read before the apex

At any intermediate dyadic depth P>=4 in a lane of raw length N, the phase difference is read only at pairs of sites i,i+P. At most one of a pair carries a selectable meeting bit because P is nonzero mod 3. Consequently the exact rank of the row on the meeting-bit register is the number of marked positions in [0,N−P) union [P,N). The only unseen live positions are in the middle gap [N−P,P), if this gap exists. This complements [the all-shadow aperture](https://github.com/eliottcassidy2000/abstract-structures/blob/e3702685908c2b858f4b3fd33f31a0e10b90579c/concepts/marked-path-jet-comparison/gilbreath-all-shadow-collisions-dyadic-apex.md): counting hidden *choices* is different from tracking one selected moment trade at address zero. The common-wheel filter must be applied to the [entire tiled union](https://github.com/eliottcassidy2000/math/blob/7a6bb6b47c2e3cf87b66a64d9eae52712811fc89/research/weil-gilbreath-tiled-meeting-fibres-exact-active-prime-cutoff.md), not separately to each surviving binary address. None of these apex computations concerns the wall starting at prime 2.

```js

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
for(let r=1;r<=512;r++)for(let s=0;s<=1;s++){
 let d=3*r-1+s,w=pc(d),n=0,c=0;
 for(let j=d;;j=(j-1)&d){n+=+(j%3===1);c+=+(j%3===2);if(!j)break;}
 if(n!==(2**w+(s?-1:2)*(-1)**w)/3||!(c&1))throw Error("apex");
}
for(let q of [5,7,11,13,17,19,23,29,31,37,41])for(let r=1;r<=q;r++){
 const a=q%3===1?(q-1)/3:(q+1)/3;let good=false;
 for(let M=1;M<q;M++){
  let S=new Set([(3*r*M)%q]);
  for(let j=0;j<r;j++)for(let t of [0,M,M+1,2*M+1])S.add((3*j*M+t)%q);
  if(S.size<q)good=true;
 }
 if(good!==(r<q-a-(q%3===1?1:0)))throw Error([q,r]);
}

```
