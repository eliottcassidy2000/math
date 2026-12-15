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

## Mod 30: the first safe realizations and the negative hot-side scan

The 206-span minimum has two orientations up to swapping borders. Through terminal label **7,000,000,000**, the segmented prime replay finds no hot word in either orientation, but sees both safe forms. Their first starts and exact consecutive labels are:

```
1105289747 1105289749 1105289819 1105289921 1105289953
1759016327 1759016359 1759016461 1759016531 1759016533
```

These are (2,70,102,32) and (32,102,70,2), respectively, both height 2. The two height-62 partners are (32,70,102,2) and (2,102,70,32). Every admissible instance starts at 17 mod 30. Their simultaneous absence in this finite range is not nonexistence. The first safe words were separately trial-divided over their entire spans.

```js
function search(limit=250000000){
 const sq=Math.floor(Math.sqrt(limit)),s=new Uint8Array(sq+1),base=[];
 for(let q=3;q<=sq;q+=2)if(!s[q]){base.push(q);for(let j=q*q;j<=sq;j+=2*q)s[j]=1;}
 const H=1<<19,b=new Uint8Array(H), pat=[[2,70,102,32],[32,70,102,2],[32,102,70,2],[2,102,70,32]],want=[[2,26,38,12],[12,26,38,2],[12,38,26,2],[2,38,26,12]];
 const hits=pat.map(()=>Array(30).fill(0)),other=want.map(()=>Array(10).fill(0));let p0=0,p1=0,p2=0,p3=0,p4=2;
 outer:for(let L=3;L<=limit;L+=2*H){
  const R=L+2*(H-1);b.fill(0);
  for(const q of base){if(q*q>R)break;let h=Math.max(q*q,Math.ceil(L/q)*q);if(!(h&1))h+=q;for(let j=(h-L)/2;j<H;j+=q)b[j]=1;}
  for(let j=0,x=L;j<H&&x<=limit;j++,x+=2)if(!b[j]){
   p0=p1;p1=p2;p2=p3;p3=p4;p4=x;
   let A=p1-p0,B=p2-p1,C=p3-p2,D=p4-p3;
   if((A===2||A===32)&&(D===2||D===32)&&(B===70||B===102))for(let k=0;k<4;k++){let t=pat[k];if(A===t[0]&&B===t[1]&&C===t[2]&&D===t[3]&&!hits[k][p0%30])hits[k][p0%30]=p0; if((hits[0][17]&&hits[1][17])||(hits[2][17]&&hits[3][17]))break outer;}
   if((A===2||A===12)&&(D===2||D===12)&&(B===26||B===38))for(let k=0;k<4;k++){let t=want[k];if(A===t[0]&&B===t[1]&&C===t[2]&&D===t[3]&&!other[k][p0%10])other[k][p0%10]=p0;}
  }
 }
 return {limit,hits,other};
}
const got=search(7000000000).hits.map(a=>a[17]);
if(got.join()!=="1105289747,0,1759016327,0")throw Error("prime scan");
```
