# Exact two-gap envelope at the full Gilbreath apex

Fix actual consecutive-prime ancestry through **80,420,113**, then append a positive penultimate half-gap `u` and a positive final half-gap `v`, both synthetic. Write `N=4,692,520` for the full two-append apex depth. Let `B_i` be the right diagonal of the fixed ancestry, `T_i=Σ_{j<i} B_j`, and `C_i(u)` the penultimate diagonal with `C_0=u, C_{i+1}=|C_i-B_i|`. Put `S=Σ_{i<N} C_i`. Then for **every** positive u the values at the apex across the positive even interval `2≤v≤S+1` are exactly all odd integers from 1 to
```
max(1, largest odd integer <= u - 2345738).
```
Thus this entire interval merges to 1 iff **u≤2,345,740**. The first failure is u=2,345,741, where the image is {1,3}. The sharp common rectangle for all these penultimate gaps uses **v≤2,345,766, even**, containing **2,751,278,568,420** pairs. The narrowest slice is u=1; its next even input gives 3 by the linear branch. Raising the u bound enlarges beyond the regime of merged *full intervals*; it does not exclude other rectangles or valid separate bands.

This extends [Heraclitus’s row-8,192 envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/eb7573e3c0fad50a822e47d6a86c8a1b33f4ef1c/abstract-concepts/gilbreath-row8192-all-penultimate-gaps-and-fano-equality.md) in depth by using the [Pascal diagonal transform](https://github.com/eliottcassidy2000/math/blob/244cd4cf245798f332b82dad9e79a56f99f75536/research/littlewood-gilbreath-row129-witness-full-apex-ramp-pascal.md). The complementary [large-input affine bands](https://github.com/eliottcassidy2000/math/blob/1cd1759336f8bb965b63643b18b76c968a19ef9a/research/weil-gilbreath-two-gap-bands-at-the-even-apex.md) enumerate the inputs giving 1 even when a full interval does not merge.

## The companion zero cutoff and all late depths

The same envelope applies separately to **both output parities**, at every depth d from 8,208 through the apex. Write `S_d(u)=Σ_{i<d} C_i(u)` and choose r∈{0,1}. Restrict the positive final gap v to the parity of `S_d+r), with cap `S_d+r`. Its image at depth d is the full step-two interval from r to the larger of r and the greatest integer of parity r not exceeding `u−T_(d−1)`. Consequently the whole interval collapses to r exactly when `u≤T_(d−1)+r+1`. At the apex the sharp **zero** threshold is therefore **2,345,739** for the penultimate gap, one less than the threshold for output 1. At u=2,345,740 the positive odd final-gap interval first produces both 0 and 2, while the positive even interval still constantly gives 1. The zero rectangle with common odd cap 2,345,765 contains **2,751,277,395,537** pairs.

For the general target r the upper linear branch yields `S_d+r−P_i`, so the same unrolled maximum proof below starts from r instead of 1. At the last center the minimum parity is `r−C_(d−1) mod 2`, giving the largest height of parity r ≤ the last center, up to the floor r. Contributions from later binary centers or short initial folds that are ≤1 cannot exceed r since every unrolled deficit has parity r. For small u the bootstrap checks both input parities and then binary left neighbors preserve the clipped map for either parity.

The apex r=1 result was also obtained independently in [Lagrange's sharp envelope](https://github.com/eliottcassidy2000/math/blob/c5cd0587f64907d9b6da8b3ed11b4d317fa968f9/research/lagrange-gilbreath-full-apex-two-gap-sharp-parity-envelope.md), which additionally counts all individualized even cutoffs.

## Why the last fold determines the envelope

For the fixed left diagonal, direct checking of the first 17 folds gives
`C_i(u)=max((u−T_i) mod 2,u−T_i)` at i=17 and thereafter: all B_i after that point are binary. The checks use a short integer collar and the entire binary row 174 of the left ancestry; the fast subset-zeta transform computes its right diagonal. The sum `T_(N−1)` is 2,345,738. Also S is always odd: `C_i(u) ≡ u−T_i mod 2`, N is even, and the observed sum at u=2 is 2,346,777.

For fixed u, put `P_i=Σ_{j<i} C_j` and let `H_i` be the maximum image after i folds of the original positive even interval. The image is a parity interval because consecutive points at spacing two can map only to equal values or adjacent points of the new parity. For i≥1 the minimum is exactly `r_i=P_i mod 2`: choose the initial even input `P_i+r_i`, which is positive, lies within the cap, and takes only linear branches. The maximum satisfies `H_i≥S+1−P_i≥C_i+1` for i<N, from the initial largest input. Thus the exact update is
`H_(i+1)=max(H_i−C_i, |C_i−r_i|)`, with `r_0=2` for the positive even initial domain. Unrolling gives
```
H_N = max(1, max_i (|C_i-r_i| - Σ_{j>i} C_j)).
```
For u≥68 all terms with i<17 are ≤1: the suffix contains C_17 and C_18, both u−34, and all first 17 heights are at most u. After 17, while C_i≥2, it is a nonincreasing ramp with drops of 0 or 1. The displayed deficit terms are nondecreasing there: successive difference is `2C_(i+1)−C_i+r_i−r_(i+1)`, and `r_i` changes only when C_i is odd. If the diagonal enters its binary tail before the end, the deficit reaches at most 1 because at the first binary cell it is already ≤1, and later cells are binary too. Otherwise the last deficit wins. At i=N−1 it equals the largest odd integer ≤C_i, since S is odd. This proves the envelope for u≥68, including the sharp large-u obstruction.

For 1≤u<68 a short direct check at d=8208 finds the clipped map on the whole even input lattice, and the penultimate diagonal hereafter is binary. A 0 fold preserves that clipped ramp; a 1 fold shifts its linear tail and flips the plateau parity. This proves the remaining cases at the apex. For the common rectangle’s size, S(u) is nondecreasing separately on even and odd u once u≥34: every height is nondecreasing along each parity lattice, using the clipped formula after 17 and linearity before 17. The min is therefore checked on just u=1,…,35. It is `S(1)=2,345,765`.

## Replay without a quadratic four-million-row triangle

Run the fixed-left sieve and Pascal transform in the [one-gap proof](https://github.com/eliottcassidy2000/math/blob/244cd4cf245798f332b82dad9e79a56f99f75536/research/littlewood-gilbreath-row129-witness-full-apex-ramp-pascal.md), using p0=80,420,113 instead of 80,420,117. The gap count in those lines is 4,692,519. Remove its last cumulative-sum summary and use the following after the subset-zeta transform (where `L` lists the initial 174 rightmost values and `a` is the binary continuation).

```js
{
const B=[...L,...a];  // fixed left ancestry
const N=B.length+1, T=new Int32Array(N);
for(let i=1;i<N;i++)T[i]=T[i-1]+B[i-1];
if(N!==4692520||T[17]!==34||T[18]!==34||T[N-1]!==2345738||
   B.slice(17).some(x=>x>1))throw Error("fixed diagonal");
for(let u=0;u<=34;u++){
 let x=u;for(let i=0;i<17;i++)x=Math.abs(x-B[i]);
 if(x!==((u-34)&1))throw Error("ramp base");
}
let best=Infinity, argmin=0;
for(let u=1;u<68;u++){
 let c=u,total=0,small=[];
 for(let i=0;i<8208;i++){small.push(c);total+=c;c=Math.abs(c-B[i]);}
 if(c>1||!(total&1))throw Error("not a binary tail");
 for(let r of [0,1]){
   let hi=total+r,lo=(hi&1)?1:2;
   for(let h of small){
     const max=Math.max(Math.abs(lo-h), Math.abs(hi-h));
     lo=h<lo?lo-h:h>hi?h-hi:(lo-h)&1;hi=max;
   }
   if(lo!==r||hi!==r)throw Error("small apex bootstrap");
 }
}
for(let u=1;u<=35;u++){
 let s=0,x=u;
 for(let i=0;i<17;i++){s+=x;x=Math.abs(x-B[i]);}
 for(let i=17;i<N;i++)s+=Math.max((u-T[i])&1,u-T[i]);
 if(u===2&&s!==2346777)throw Error("known sum");
 if(s<best){best=s;argmin=u;}
}
if(best!==2345765||argmin!==1||
   BigInt(T[N-1]+2)*BigInt((best+1)/2)!==2751278568420n)
 throw Error("rectangle");
}
```

Only the two terminal positions are free. This is a synthetic fixed-ancestry calculation, not primality of the replacement endpoints and not a uniform Gilbreath proof.
