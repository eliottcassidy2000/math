# Exact prime cutoff for two-shore single seams

The [missing-cell tensor card](https://github.com/eliottcassidy2000/abstract-structures/blob/096dbc234d8c9b2ec320143d73c698b26f98a637/abstract-concepts/deleted-tensor-cell-and-projected-curvature.md) retains which duplicate survived. On the prime side [Cauchy's exact complement test, with the corrected nine-prime census](https://github.com/eliottcassidy2000/math/blob/b21f6943239d587aee2c7881b1183d452b6dbe8a/research/cauchy-gilbreath-one-missing-cell-domino-wheel.md) uses that mark to compare two sets of missing residues. The two sets can be evaluated in closed form.

**Sharp seam-independent divisibility cutoff.** For the unit-height k×2 one-hole carrier, the slope T (the seam half-gap) must be divisible by every odd prime p≤floor((2k−1)/3) below the first prime. This improves the [individual alternating-arm bound](https://github.com/eliottcassidy2000/math/blob/3dec3379a67f8b75207330d5373420b813531dfb/research/lagrange-gilbreath-unequal-two-shore-one-missing-cell-all-widths.md), which only forces primes through ceil(k/2). Sharpness here means that one central seam has an admissible prime wheel with **no other forced prime divisors through the window length**, not that its retained entries are prime. For k=11, the necessary product goes from 15 to 105. This rules out the shape under a cap H<105 when its starts exceed 7.

## Explicit complementary intervals

Write the 2k−1 half-offsets as T i+ε b_i after translation, with ε=±1 and
b_i=(i mod 2) XOR 1[i>r]. The equal pair is at r,r+1, where r=2a+u, u∈{0,1}. Fix an odd prime p≤k, write p=2m+1, h=m+1, t=k−p. Assume T≠0 mod p.

If a<t, the right even run contains at least p sites; if a>p−2, the left even run does. Either exhausts a color by itself, so no start survives. Otherwise t≤a≤p−2. Divide all index residues by 2. The occupied sets for colors zero and one then are, respectively,
    
    [0,a] ∪ (h+[a+u,k−2]),
    [a+1,k−1] ∪ (h+[0,a−1+u]),

with interval values read modulo p. If t>m, the first color exhausts the wheel. Indeed the complement of its shifted interval starts at h+t−1 and ends at h+a+u−1, before reducing mod p. Both are now at least p; after reduction the upper endpoint is a+u−m−1≤a, already in its first interval.

If t≤m, the unoccupied residues in these divided coordinates are the ordinary, nonwrapping intervals

    C0 = [max(a+1,h+t−1), min(p−1,h+a+u−1)],
    C1 = [max(t,a+u−m),   min(a,m)].

For color zero, the possible wrapped piece of its shifted complement ends at a+u−m−1≤a and is already occupied. For color one, the unshifted complement is [t,a]; clipping by the shifted complement gives the second formula. Both intervals are nonempty under the displayed conditions, and every member of C0 is larger than every member of C1.

Thus the exact nonzero slopes are those for which the least positive residue v=ε/(2T) lies in the ordinary interval [min C0−max C1, max C0−min C1]. For such a slope the exact number of admissible starting residues is the length of C0∩(C1+v), with length meaning number of integers. No extra cyclic copy can enter this intersection: any possible difference of an element of C0 and an element of C1 lies in [1,p−1]. In the forbidden cases that count is zero. At T=0 mod p the two colors occupy two offset classes, leaving p−2 starts.

## Why the cutoff is sharp for the whole wheel

The inequality t>m is equivalent to 3p≤2k−1. For the converse take a=floor((k−2)/2), u=0. For p≤k above the cutoff, t≤m and t≤a≤p−2 (check k=3 separately, and for k≥4 use p≥ceil((k+2)/2)). So both complementary intervals are nonempty and some nonzero slope is admissible. For p>k, neither color can exhaust p since each has at most k entries. Their complements cannot be the same singleton: that would require at least 2(p−1) occupied indices across both colors, exceeding 2k−1. Thus some nonzero inverse slope again passes Cauchy's test.

The CRT chooses a slope which is zero at the forced odd primes, and nonzero and admissible at every other odd prime through 2k−1. A second CRT chooses the starts, avoiding the retained roots at each prime in that finite list. Primes larger than the window length cannot be covered by its retained forms. This certifies admissibility of the retained forms; it does not even force omitted sites composite unless further guards are supplied. In particular no prime-gap or leading-wall conclusion follows for unbounded windows.

## Replay

Compare the closed formula with all direct residue counts for p≤43 and p≤k≤2p (826,352 comparisons; ε=1, since changing sign is equivalent to replacing T by −T and reflecting the root classes).

```js
function wheel(k,r,p){const a=r>>1,u=r&1,m=(p-1)/2,h=m+1,t=k-p;
 if(t>m||a<t||a>p-2)return [];
 const L0=Math.max(a+1,h+t-1),U0=Math.min(p-1,h+a+u-1);
 const L1=Math.max(t,a+u-m),U1=Math.min(a,m);
 return Array.from({length:p},(_,s)=>s===0? p-2:(()=>{let v=1;while(2*s*v%p!==1)v++;return Math.max(0,Math.min(U0,U1+v)-Math.max(L0,L1+v)+1)})());
}
let checks=0;
for(let p=3;p<=43;p+=2){if(Array.from({length:p-2},(_,i)=>i+2).some(d=>p%d===0))continue;
for(let k=p;k<=2*p;k++)for(let r=0;r<2*k-2;r++){
const expect=wheel(k,r,p);for(let s=1;s<p;s++){
const S=new Set;for(let i=0;i<2*k-1;i++)S.add((s*i+((i&1)^+(i>r)))%p);
if((expect[s]??0)!==p-S.size)throw Error([k,r,p,s,expect,p-S.size]);checks++;
}}}
console.log(checks);```
