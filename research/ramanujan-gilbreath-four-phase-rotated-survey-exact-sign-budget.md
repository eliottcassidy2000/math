# A single named phase shift recovers the four-phase amplitude sign at even lengths

The [fixed-phase survey](https://github.com/eliottcassidy2000/abstract-structures/blob/0a96328189c7dd81c9bd783efa85bc7febcbbfa6/concepts/guarded-computation/gilbreath-four-phase-partial-interval-amplitude-inverse.md) can lose the sign of the amplitude d. Instead of changing the number of vertices, keep it and vary **which gap in the four-phase cycle starts the survey**. This repairs the sign everywhere it is possible at even lengths, with one common phase choice for all informative primes.

Let p≥7 be prime, p≤n, and d nonzero mod p. Let W_r(d;g) count valid initial residues in the n-vertex period-four tape starting at phase r=0,1,2,3, where r=0 reads the successive gaps g,g+d,g,g−d. Survey labels g are retained. Then:

* For n>3p−3 the nonsingular weights (g≠0) all vanish in every phase. No unit amplitude can be distinguished.
* For p≤n≤3p−3 and even n, signs are distinguishable exactly at phases r≡n/2 mod 2. Thus choose r=0 if n≡0 mod 4 and r=1 if n≡2 mod 4.
* For p≤n≤3p−3 and odd n, **all** phases recover the sign if n and p differ mod 4, and **all** phases erase it if they agree mod 4. In the latter case the nonsingular peaks still recover the unordered sign pair.

A signed phase has a unique nonsingular maximum at g=±d/2; which sign to use is calibrated by r and p, not by d. In particular, for a set of informative unit primes and a fixed even n, one named phase makes the CRT observation fully signed. For odd n the local sign pairs at primes with p≡n mod 4 remain independent under CRT: collecting all four phase surveys does not break them. An unlabeled phase coordinate would itself be ambiguous, since r and r+2 exchange the signs.

## Proof by two shifted intervals

Consider absolute vertex index i=r,…,r+n−1. Up to a translation its offset is 2ig + 2d·1_{i mod 4∈{2,3}}. For g≠0, divide by 8g and write a=1/4, h=(2+d/g)/4 in F_p. The two pairs of lanes each consist of two step-one intervals, one shifted by a. The second pair is translated by h. Take each pair's complement before that translation to obtain circular intervals C0,C1. Then W_r(d;g)=|C0 ∩ (h+C1)|. Negating d replaces h by 1−h. The omitted value h=1/2 corresponds to the full arithmetic progression and has weight zero since n≥p. At g=0 the weight is always p−2 for unit amplitudes.

Write n=4m+j, 0≤j<4, a_0=(p−1)/4 if p≡1 mod 4 and (p+1)/4 otherwise. Phase 0 has equal complementary lengths for j=0,3 at p≡1, or j=0,1 at p≡3, by the [fixed-phase calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/0a96328189c7dd81c9bd783efa85bc7febcbbfa6/concepts/guarded-computation/gilbreath-four-phase-partial-interval-amplitude-inverse.md). They are aligned before translation and their equal positive lengths peak at h=0; the unequal lengths have two equal peaks h=0,1.

For phase 1, using integer half-open intervals before reducing modulo p, the complementary intervals are as follows. If the length is nonpositive, interpret the interval as empty.

| p mod 4 | C0 | C1 |
|---|---|---|
| 1 | [m+1,p−a₀) | [m+1_{j≥2},p−a₀) |
| 3 | [a₀+m+1_{j≥1},p+1) | [a₀+m+1_{j≥3},p) |

Indeed the first lane indexed 0 starts its quotient coordinate at 1, the other lanes at 0. In the positive-a case p≡3 the left endpoints of both covered unions are 1 and 0 respectively; in the negative-a case p≡1 both start at −a₀. Their interiors touch or overlap because m≥a₀ except possibly n=p with p≡3, where the first interval in each pair still reaches its neighbor. Taking complements gives the table also at the empty boundaries. Thus in phase 1, equal lengths occur for j=2,3 if p≡1 (aligned at h=0), or j=1,2 if p≡3 (aligned at h=1). In the unequal case the shorter interval fits inside the longer at h=0,1 and those are its two peaks; the whole trapezoid is symmetric under h↦1−h. Phases 2 and 3 exchange the sign compared with phases 0 and 1. The table yields the stated recovery rules, and dropping to the empty interval in both phase classes first happens at n=3p−2.

The [dilated sieve archive](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/01-canon/theorems/THM-1013-dilated-sieve-compact-floor.md) distinguishes retaining a named witness from just counting legal systems. Here the named phase specifies the peak's orientation. The loss of sign when the overlap is symmetric is the familiar kind of inverse ambiguity behind [Patterson's vector-distance examples](https://journals.aps.org/pr/abstract/10.1103/PhysRev.65.195); the result here is a two-interval calculation and does not assume general autocorrelation inversion.

## Exact robustness and the 11–13 collision

On a signed phase, write L for the common length of its complements:
```
r even: L=p-a₀-m-1_{p≡1 mod 4 and j=3};
r odd:  L=p-a₀-m-1_{p≡1 mod 4}.
```
These positive lengths are at most (p+1)/2. The two sign surveys in the h coordinate are adjacent translates of the same cyclic tent, with exactly L rises of size one and L falls of size one. The omitted coordinate h=1/2 contributes zero to the difference, and the singular counts at g=0 agree. The two full named reports therefore differ in **exactly 2L positions**, by one each. If the sign pair is already known, this corrects L−1 arbitrarily wrong named count readings, sharply, or up to 2L−1 known erasures in the absence of wrong readings. It is a distance for opposite signs of one unit, not a minimum distance for arbitrary amplitudes.

At n=26, the [first phase-0 collision at primes 11 and 13](https://github.com/eliottcassidy2000/math/blob/1f3391ac0380401716714f8234e2a53b0c40dece/research/gilbreath-four-phase-crt-sign-erasure-sharp-height.md) is 8 and 47 when amplitudes must be positive and coprime to 3,5,11,13. With phase **1** and the same 26 vertices, the primes are both signed. The smallest difference is now a multiple of 143. The first admissible pair with this difference is 8 and 151: smaller positive eligible lower amplitudes 1,2,4,7 have upper partners divisible by 3 or 5. The phase change raises the first ambiguity height from 47 to 151 without adding any vertices.

## Exact replay

```js
function survey(p,n,d,r){
const mod=x=>(x%p+p)%p;
return Array.from({length:p},(_,g)=>p-new Set(Array.from({length:n},(_,i)=>{const j=i+r;return mod(2*j*g+2*d*Number(j%4>=2));})).size)
}
let checks=0;for(let p of [7,11,13,17,19,23,29,31,37,41,43,47,53])
for(let n=p;n<=4*p;n++)for(let r=0;r<4;r++){
 const w=survey(p,n,1,r),v=survey(p,n,p-1,r),a0=p%4===1?(p-1)/4:(p+1)/4,m=n>>2,j=n%4;
 const L=r%2?p-a0-m-Number(p%4===1):p-a0-m-Number(p%4===1&&j===3);
 const vis=n<=3*p-3&&(n%2?n%4!==p%4:r%2===(n>>1)%2);
 let H=0;
 for(let i=0;i<p;i++)if(w[i]!==v[i]){
  H++;if(Math.abs(w[i]-v[i])!==1)throw Error([p,n,r]);
 }
 if(H!==(vis?2*L:0)||(n>=3*p-2&&w.slice(1).some(Boolean)))throw Error([p,n,r,H,L]);
 if(vis){
   const t=(r>=2?-1:1)*(r%2===1&&p%4===3?1:-1);
   const g=Array.from({length:p},(_,k)=>k).find(k=>2*k%p===(t+p)%p);
   if(w[g]!==L||w.filter((x,i)=>i&&x===L).length!==1)throw Error([p,n,r,g]);
 }
 checks++;
}
if(checks!==4504)throw Error(checks);
```
No prime-run frequency or Gilbreath conclusion is claimed.
