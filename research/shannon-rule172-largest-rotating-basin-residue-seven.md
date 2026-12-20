# The largest rotating Rule 172 basin has an exact mod-seven law

Use [Fermat's indexed phase fibers](https://github.com/eliottcassidy2000/math/blob/101b54ecc8606715ec1459143c717b00ae80cb94/research/fermat-rule172-ring-attractor-gap-fibers.md). A moving zero pattern with cyclic gaps d_i≥3 has phase weight ∏r(d_i), r(d)=floor((d−1)/2), and its orbit basin multiplies this by its spatial period. For every width n≥52, the largest basin of a **nonconstant rotating orbit** is
```
n · P_r · 3^((n−D_r)/7),  r=n mod 7.
```
The optimal defect blocks (gaps other than 7), their total lengths and products are:
```
r    block            D_r    P_r
0    5,9               14      8
1    9,9,9,9           36    256
2    9                  9      4
3    9,9,9,9,9         45   1024
4    9,9               18     16
5    5                  5      2
6    9,9,9             27     64
```
Append the remaining 7-gaps and keep all non-7 gaps contiguous. This attains full spatial period n. In particular, at widths divisible by seven the phase maximizer (all gaps 7) does **not** maximize the orbit basin: replacing two 7s by a 5 and a 9 costs only a factor 8/9 in phase weight and raises the orbit multiplier from 7 to n.

## Finite residue optimization

A gap d≥12 can be replaced by 5 and d−5 without reducing phase weight. This follows from 2r(d−5)≥r(d) (at d=12 verify 6≥5; for d≥13 use r(d−5)≥r(d)−3 and r(d)≥6). Iterating leaves only d≤11, though allowing 12 and 13 changes nothing. Every retained d≠7 has strictly positive normalized cost d·log(3)/7−log r(d), verified directly at d=3,…,13. For each residue, minimize the total of these costs over nonempty ordered defect lists. This is a shortest path on seven residues starting at zero. A minimum for a nonzero residue cannot revisit a residue; for residue zero take a shortest nonempty cycle. Hence at most seven defect gaps suffice in the optimization. Comparing products after taking seventh powers uses integer arithmetic only. The replay below gives the table.

Every non-all-seven pattern has orbit period ≤n and is subject to the phase bound in its residue. Each table row can be realized at n≥52 because D_r≤45 and D_r≡n mod 7. With at least one gap 7 and a single contiguous defect block, there is exactly one cyclic transition from a 7 to a non-7 gap. A proper spatial period must preserve that unique transition, so the orbit length is n. The all-7 pattern is available only if r=0; at n≥52 its basin 7·3^(n/7) is strictly smaller than n·(8/9)·3^(n/7). The constant all-one attractor, with at most three starting seeds, is not part of this optimization.

For comparison, the largest fixed-target basin is F_n−1 (one surviving 1), since (F_a−1)(F_b−1)<F_(a+b)−1 for a,b≥3 by the Fibonacci addition identity. Thus the fixed-sector extreme grows faster than the rotating-sector extreme even after multiplying the latter by n.

```js
let prev=[{P:1n,D:0,A:[]}], best=Array(7).fill(null);
function wins(x,y){
  return !y || x.P**7n*3n**BigInt(y.D)>y.P**7n*3n**BigInt(x.D);
}
for(let count=1;count<=7;count++){
  const next=Array(7).fill(null);
  for(const u of prev)if(u)for(let d=3;d<=13;d++)if(d!==7){
    const x={P:u.P*BigInt((d-1)>>1),D:u.D+d,A:[...u.A,d]},r=x.D%7;
    if(wins(x,next[r]))next[r]=x;
    if(wins(x,best[r]))best[r]=x;
  }
  prev=next;
}
if(best.map(x=>x.D).join()!=="14,36,9,45,18,5,27")throw Error("length");
if(best.map(x=>x.P).join()!=="8,256,4,1024,16,2,64")throw Error("weight");
```

Archive connections: [rooted perspective](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) separates a phase from its orbit; [cyclotomic clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) illustrates why phase mass and period should not be merged early; [guarded ternary addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) suggest the finite residue repair to a dominant repeating block. This is a Rule 172 ring theorem, not a Rule 30 or prime statement.
