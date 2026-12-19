# An integral four-point zero line in the cubic Chan–Pak return

[Equal-step control](https://github.com/eliottcassidy2000/math/blob/612cfc986d1bfe8d83b778ded3158da93e252a9d/research/chan-pak-cubic-clock-equal-step-smith-defect.md) forbids a nontrivial progression of three zero phases in an irreducible cubic clock. Nonuniform times behave differently: the offsets **0,13,16,17** give four points on one projective line, and two marked reads invert the integer observation bank with no loss.

In Z[θ], θ³=θ²+θ+1, multiplying a coefficient triple (x,y,z) by θ sends it to (z,x+z,y+z). Set b=47θ+56θ². Iteration gives θ^13=274+9b, θ^16=1705+56b, θ^17=3136+103b. Thus for every clock and s≥2:
```
f_s      = 9 f_(s+16) − 56 f_(s+13),
f_(s+17) = 2 f_(s+16) −    f_(s+13).
```
The pairs (13,16) and (16,17) each recover all four over any coefficient ring. One read cannot recover the rank-two family of linear observations. The other pair determinants, up to sign, are 9,56,103 for (0,13),(0,16),(0,17), and 2 for (13,17). A pair recovers the whole bank over a ring exactly when its determinant is a unit. Here the coordinate row (47,56) is primitive and pairs (13,16),(16,17) are unimodular, so the full four-read bank has Smith factors 1,1,0. The common gcd is exactly gcd(f_(s+13),f_(s+16)), without dividing any read. The short stencil 0,3,4 comes from θ^17=2θ^16−θ^13; the new information is that the extra point at offset 0 lies on the same line with an integral inverse.

At any irreducible full-projective prime, the two independent reads have one common projective zero. Any orbit with full projective transitivity has exactly one starting phase per period on which all four reads vanish mod p. On a shorter orbit, the same zero occurs precisely if its projective point is in the orbit. At five the explicit phases for all four zeros are:

| Count modulus | Period | Interval–interval | Interval–Paley | Paley–Paley |
|---:|---:|---:|---:|---:|
| 5 | 31 | 15 | 18 | 21 |
| 25 | 155 | 139 | none | none |
| 125 | 775 | 294 | none | none |
| 625 | 3875 | none | none | none |

This is an exact finite comparison at the terminal depth (so it excludes all greater five-adic depths). It is not a claim that these are the only collinear integral offset patterns.

```js
const starts=[[81281,95481,190337],[82467,97335,193995],[83673,99225,197721]];
const rows=[[5,31,[[15],[18],[21]]],[25,155,[[139],[],[]]],
 [125,775,[[294],[],[]]],[625,3875,[[],[],[]]]];
for(const [q,L,expected] of rows){
 const found=starts.map(a=>{
  let v=a.map(x=>x%q), initial=v.join(), z=[], hits=[];
  for(let s=0;s<L;s++){z.push(v[0]===0);v=[v[1],v[2],(v[0]+v[1]+v[2])%q];}
  if(v.join()!==initial) throw Error("period");
  for(let s=0;s<L;s++)if(z[(s+13)%L]&&z[(s+16)%L])hits.push(s+2);
  return hits;
 });
 if(JSON.stringify(found)!==JSON.stringify(expected))throw Error("phase");
}
```

Mechanism comparisons (not implication): the [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) keeps Smith stages, the [missing mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) uses genuinely independent marked reads, and [the rooted change-of-size ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) keeps transport maps rather than raw counts.
