# Rule 30’s bare fold: exact density without pins and exact cross-fault radius

**Proved, in the two-wing extension model.** Start with the genuine Rule 30 fold at row six and choose every subsequent cross-wing bit freely. At each prefix, use the [intrinsic center test](https://github.com/eliottcassidy2000/math/blob/a1d26a5ce7f03916fe001705ca059e1a88520c99/research/rule30-two-wing-all-time-rigidity-intrinsic-peeling.md): take the source among vertices whose two neighborhoods are transitive. Here “passing” means locating the physical center at *every* prefix, which recovers both signed wings and the history. The [one-pin collar](https://github.com/eliottcassidy2000/abstract-structures/blob/26f27897ab1a7a19e55010be574a8ea5a2a5ce50/abstract-concepts/rule30-bare-fold-one-pin-per-row-sharp-robust-collar.md) gives a maximal free-bit face, but the full valid family is much larger: the proportion passing tends to **0.973784930640165…**.

## Birth test and distance

At birth s, the new negative beats every older negative and the center. Its in-neighborhood lies wholly on the positive wing. Let a positive column be *bad at birth* if it beats at least one older negative, and let W_s count the bad columns beaten by the newborn negative. Its out-neighborhood has a cycle iff W_s>0: a contributing column forms a triangle with the center and an older negative. Conversely, if none contributes, every older negative and the center precede all included positives in a single transitive order. Thus the newborn is excluded exactly when W_s>0. Excluded vertices stay excluded: the old triangle survives in its original neighborhood at every later prefix. The row-six seed is fixed and its negative vertices already excluded. Hence the full history passes iff every W_s>0.

The minimum number of flips of **fresh cross-wing bits** needed to make some prefix fail is exactly min_s W_s. Each contributing column needs a separate edit, since preserving that column preserves its triangle at that birth; and flipping just the newborn arc in each contributing column attains the bound. Seed arcs, wing arcs and center arcs cannot be edited. This recovers the physical signed labels, not the pristine matrix after corruption. In particular the [wing/center invisible flips](https://github.com/eliottcassidy2000/math/blob/eb73d38646db3574e1ccdcfba4f3af5cc8fdd5da/research/littlewood-rule30-one-arc-invisible-flips-and-even-cycles.md) are outside this robustness claim.

## Exact transfer

Track g positive columns beaten by **all** current negatives. At row six g=1 (just +1). On adding column +s it is beaten by all old negatives in exactly one of its 2^(s−1) fresh assignments. Let h=1 in that case and 0 otherwise. Before the newborn row, the pools therefore have g+h good columns and B=s−g−h bad ones. To survive r cross flips require W_s≥r+1; the bad pool contributes 2^B−sum_{i=0}^r binom(B,i). Exactly j good bits must be one to leave j good columns, contributing binom(g+h,j). The transition multiplies these factors and the new-column assignment count (1 or 2^(s−1)−1). This counts cross assignments, hence distinct ordinary unlabeled boards passing at all prefixes: the final intrinsic center anchors both wing orders, which distinguish every pair of assignments.

| r | Row-seven passing assignments (out of 8192) | Limiting fraction, rounded to 12 decimals |
|---:|---:|---:|
| 0 | 8062 | 0.973784930640 |
| 1 | 7286 | 0.805063503779 |
| 2 | 5356 | 0.413692723444 |
| 3 | 2796 | 0.082936388011 |
| 4 | 886 | 0.003578913286 |
| 5 | 126 | 0.000014553303 |
| 6 | 0 | 0 |

The numbers in the right column are not extrapolations. At an unrestricted fair random birth s≥8, E(2^(g+h))=(1+2^(7−s))(1+2^(1−s))^(s−6)<2 by independence across columns. The first factor is the surviving good seed column; the other five seed columns are permanently bad. Thus the unconditional chance W_s≤r is at most 2^(1−s) times sum_{i=0}^r binom(s,i). For r≤5 the tail after 96 is bounded by sum_{s≥97} 12s^5/2^s < 3×10^−18, by comparing consecutive terms. Six faults already defeat every row-seven extension since +1 is not bad at that birth.

The structural dictionary is between a named triangle witness, a disjoint-column deletion certificate, and a one-coordinate count transfer. It uses the distinction in the [atlas between local updates and global reads](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/local-update-global-read): the count g is sufficient for enumeration but cannot tell which named arcs to keep. No statement about the unrestricted Rule 30 dynamics, score-only recovery, or Collatz follows.

```js
const choose=(n,j)=>{let z=1n;for(let i=1;i<=j;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
function count(t,r){
 let v=[0n,1n];
 for(let s=7;s<=t;s++){
  let w=Array(v.length+1).fill(0n);
  for(let g=0;g<v.length;g++)if(v[g])for(let h=0;h<=1;h++){
   let B=s-g-h,a=(1n<<BigInt(B));
   for(let i=0;i<=Math.min(r,B);i++)a-=choose(B,i);
   const m=v[g]*(h?1n:(1n<<BigInt(s-1))-1n)*a;
   for(let j=0;j<=g+h;j++)w[j]+=m*choose(g+h,j);
  }v=w;
 }return v.reduce((a,b)=>a+b,0n);
}
function dec(num,den,d=18){return (num*10n**BigInt(d)/den).toString().padStart(d,"0")}
const small=[8062n,7286n,5356n,2796n,886n,126n,0n];
for(let r=0;r<=6;r++){
  if(count(7,r)!==small[r])throw Error("row-seven mismatch");
  console.log(r,dec(count(96,r),1n<<9180n));
}
```
