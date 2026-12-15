# Exact four-gap sign-twin spans for every even modulus

In a four-gap tape with positive even gaps and a unique maximum, suppose two orders of the same multiset preserve the maximum slot, the entire signed comparison transcript (including ties), and the ordered prime-label residues modulo an even M. Ask for one apex at most four and the other above four. Require genuine five-point admissibility for each word: no prime covers all its offsets, with a **common** starting class mod M for the two words. Then the exact minimum span is

| Modulus class | Minimum span |
| --- | ---: |
| M not divisible by 6 | 6M+24 |
| M divisible by 6, M not congruent to 12 mod 30 | 6M+26 |
| M congruent to 12 mod 30 | 6M+32 |

The table is a wheel theorem, not a claim of actual primality for every M. It refines the [earlier partial-wheel minima](https://github.com/eliottcassidy2000/math/blob/420e45730e64c5edabdb5a80d64f74c84555fddf/research/heraclitus_gilbreath_shortest_complete_sign_wheel_twins_20261215.md). For **M=10** the true prime minimum is **84**, not the 78 obtained by excluding multiples of 2 and 5 alone. The span-78 words have offsets filling all three classes mod 3. The two following actual windows attain 84:

```
4215317  4215319  4215347  4215389  4215401
12673567 12673579 12673607 12673649 12673651
```

Their gaps (2,28,42,12) and (12,28,42,2) have common maximum slot three, label residues (7,9,7,9,1) mod 10, and signs `++- / -+ / +`. The two heights are 4 and 24. An excluded wheel prime cannot evade the lower bound for actual consecutive twins: a marked label divisible by a prime divisor of M must be that prime in both windows, fixing the consecutive block; for the other relevant primes 3 or 5, the span-78 candidate contains several marked offsets in at least one forbidden class or requires a small window. The replay below checks all exceptional starts at most 5 separately for M=10.

## Why the only possible move swaps the borders

If the maximum is first, the signs inside the last three gaps determine the rank of their middle gap. Either the three are fixed, or their two exterior values can be exchanged. In the latter case the middle is a strict extremum, and the second comparison of the first folded row orders the two exterior values, so they cannot be exchanged without changing its sign. If gaps coincide, the comparison zeros already record the equalities. The maximum-last case is its reversal.

Put the maximum in slot two and write the tape (a,b,c,d). The sign of the first comparison of the first folded row is the sign of a−c, since the parents are b−a and b−c. The last initial comparison gives the sign of d−c. These fix the value of c by its rank among the three nonmaximum values, and any remaining ambiguity only exchanges a and d. If c is below both ends, the second folded row has entries a−c and b−d; their signed difference is invariant under swapping a,d. If c is above both ends, let t=b−c. The second folded row has entries c−a and |c−d−t|. If c−d−t is negative for both orientations, the final signed difference remains invariant; if its sign differs the transcript has already changed. An equality in both is impossible for distinct ends. Thus a height collision requires c−max(a,d)>t. In that chamber the two final signed differences are a−d−t and d−a−t; preserving their signs forces t>|a−d|. Their absolute values are t−s and t+s with s=|a−d|. Reversing so that the maximum is in slot three, and naming the smaller border a, gives exactly the pair below.

## Pricing the chamber

Put d=a+s, c=b+t, t=s+e. The safe height is e∈{2,4}. The ordered residues require s be a positive multiple of M, and the strict chamber inequality says b=a+2s+e+2+2j for an integer j≥0. Hence the span is
```
6s + 4a + 3e + 4 + 4j.
```
For s=M, the overhead 4a+3e+4+4j can always be at most 32, as the table replay proves. For s≥2M the span is at least 12M+18, larger than the displayed answers for M≥4, and also for M=2 where the overhead is 24. It therefore remains to check at most ten (a,e,j) choices under overhead 32.

Because each word has five marked offsets, only 2,3,5 can obstruct its admissibility. For q among those dividing M, check that the two words share an allowed starting class mod q; for q not dividing M, the choices may differ and CRT keeps them consistent with the common mod-M start. Prime divisors of M greater than five cannot obstruct the shared start: the two offset words agree mod M. The small check thus depends only on M mod 30. For each even class the minimum is attained with a=2. The pair (e,j) is (4,0) in the nonmultiples of 6, (4,2) in class 12, and (2,2) otherwise.

For any chosen M, Dickson's conjecture would realize each minimizing word as consecutive primes in the prescribed common residue mod M: independently force each unmarked offset to be composite with a different auxiliary prime exceeding the span and M, while keeping the marked affine forms admissible. That is a conditional lifting, not part of the unconditional table.

## Replay of the finite tests

```js
const O=g=>{let s=0;return [0,...g.map(x=>s+=x)];};
const starts=(v,q)=>Array.from({length:q},(_,i)=>i).filter(i=>v.every(x=>(x+i)%q!==0));
function admissible(g,h,M){
 return [2,3,5].every(q=>{
  const a=starts(O(g),q), b=starts(O(h),q);
  return M%q===0?a.some(x=>b.includes(x)):a.length&&b.length;
 });
}
for(let M=30;M<60;M+=2){
 let B=Infinity;
 for(const a of [2,4])for(const e of [2,4])for(let j=0;j<=3;j++){
  const z=4*a+3*e+4+4*j;
  if(z>32)continue;
  const d=a+M,b=a+2*M+e+2+2*j,c=b+M+e;
  if(admissible([a,b,c,d],[d,b,c,a],M))B=Math.min(B,z);
 }
 const expected=M%6===0?(M%30===12?32:26):24;
 if(B!==expected)throw Error("wheel table "+M);
}
function prime(n){
 if(n<2||n%2===0)return n===2;
 for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;
 return true;
}
const primes=(n,S)=>Array.from({length:S+1},(_,j)=>n+j).filter(prime);
const G=p=>p.slice(1).map((x,i)=>x-p[i]);
const starts10=[4215317,12673567], W=starts10.map(n=>primes(n,84));
if(W.map(G).join("|")!=="2,28,42,12|12,28,42,2")throw Error("actual twins");
// Only the nondividing small prime 3 could invalidate admissibility
// without a common marked prime; enumerate all such consecutive windows.
for(let n=2;n<=5;n++)if(prime(n)){
 const p=primes(n,84).slice(0,5);if(p.length!==5)continue;
 const g=G(p),s=p[4]-p[0];
 if(s>=84)continue;
 const a=g[0],d=g[3],b=Math.min(g[1],g[2]),c=Math.max(g[1],g[2]),t=c-b;
 if((a-d)%10===0&&a!==d&&b-Math.max(a,d)>t&&
    t>Math.abs(a-d)&&t-Math.abs(a-d)<=4&&t+Math.abs(a-d)>4)throw Error("small exception");
}
```
