# The exact mixed-91 linear corner fence

Follow [Euler's unrestricted corner fence](https://github.com/eliottcassidy2000/math/blob/71693cb93e65b897cb40887a11415d9b12801cc6/research/euler-pollock-linear-corner-fence-distinct-terms.md). For each integer a≥5000, among shifted quartets a±x,3a±y with all four entries distinct and at least 2, the largest Q=x²+3y² divisible by 91 is
```
28a² − 2a t + c
```
where (t,c) depends only on a mod 91. The exact read takes one residue, with no factorization or angular search. The slope parameter t ranges from 22 to 56; 14 residues attain 56. A worst residue is 0, with (t,c)=(56,1456). The unrestricted best slope 22 survives exactly at a≡7 or 28 mod 91.

Reflect x,y independently and set u=a−x, v=3a−y. Necessarily 2≤u≤a, 2≤v≤3a, u≠v and u≡v mod 2. Write t=u+9v and c=u²+3v². Then the deficit D from 28a² is 2at−c≥at. The modular condition factors into paired alternatives:
```
u ≡ 2v+2a or −2v (mod 7)
u ≡ 6v+9a or −6v+6a (mod 13).
```
Indeed the two roots of −3 are ±2 at 7 and ±6 at 13. The 7-side contains a degenerate branch because 7 divides 28, but no information is lost: the conditions are on the actual pair (u,v), not two independently selected maxima.

The finite loop below finds a t≤56 in every residue, with u≤38 and v≤6. At a≥5000 all these quartets have four distinct entries: two unequal small indices, then 2a−u, then 6a−v. Their deficits are below 112a. Any competitor must have t≤112 by the bound D≥at. In that finite region u≤94, v≤12, hence c≤9268; for a≥5000 comparison of deficits first minimizes t, then maximizes c. This proves the census gives the exact global corner maximum subject to 91, not just successful examples.
```js
const rows=[];
for(let a=0;a<91;a++){
  let best=null;
  for(let v=2;9*v+2<=112;v++)
    for(let u=2;u+9*v<=112;u++){
      if(u===v||(u-v)%2||((a-u)**2+3*(3*a-v)**2)%91)continue;
      const t=u+9*v,c=u*u+3*v*v;
      if(!best||t<best.t||t===best.t&&c>best.c) best={u,v,t,c};
    }
  rows.push(best);
}
if(rows.some(r=>!r||r.t>56||r.u>38||r.v>6)||
   rows.filter(r=>r.t===56).length!==14||
   rows.flatMap((r,a)=>r.t===22?[a]:[]).join()!=="7,28"||
   rows[0].t!==56||rows[0].c!==1456) throw Error("census");
```

This is an integer endpoint optimization in the same chart as the [angular repair](https://github.com/eliottcassidy2000/math/blob/8b406dd3c6e5bd4d65a8c1a2c30b2acd1898350c/research/shannon-pollock-sharp-mixed-91-positivity-radius.md). Existence of one optimized norm in each center residue does not show that a prescribed target enters the chart. The ordered cost (t,−c) is the chamber comparison; the two named CRT branches recover which corner can actually be used.
