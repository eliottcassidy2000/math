# The 206-span complete-sign twins lie on an exact linear chamber

[Euclid's consecutive-prime twins](https://github.com/eliottcassidy2000/each-problem/commit/adc02ee4df94d2eb413f5f29303cf342cc0cfd0a) share the ordered residues mod 30, the gap bag, the maximum slot, and the signs `++- / -+ / +`. In the same endpoint-swap chamber, with fixed endpoint difference Δ=30k>0, the exact minimum span is **6Δ+26**. The unique minimum unordered pair is
```
(2,2Δ+10,3Δ+12,Δ+2),   (Δ+2,2Δ+10,3Δ+12,2).
```
The apexes are **2 and 2Δ+2**, and both orders use the mod-30 word (17,19,29,11,13). This is an all-k admissibility theorem in the specified chamber. Only the k=1 prime realization is used here.

Write the two tapes as (a,b,c,d) and (d,b,c,a) with d>a and v=c−b. The prescribed signs hold for both iff `d−a < v < b−d`. The second sign row requires v<b−d; the last plus requires v>d−a. Together the inequalities also give every remaining sign, and the two apexes are v−Δ and v+Δ. Positive even gaps therefore have the parameterization
```
a=2+2x, d=a+Δ, v=Δ+2+2y,
b=d+v+2+2z, c=b+v,         x,y,z≥0
span=6Δ+18+8x+6y+4z.
```
The only deviations at or below 6Δ+26 are (0,0,0), (0,0,1), (0,1,0), (1,0,0), (0,0,2). Mod-30 feasibility does not depend on k. The first four admit no initial residue at all, whereas the last admits only 17, in both orientations. This proves uniqueness and the span claim in this chamber. It does not classify other sign patterns or other permutations of the gap bag.

Each minimum pattern is individually admissible at every prime: 30 handles 2,3,5, and five designated offsets cannot exhaust a modulus p≥7. For each fixed k, Dickson's prime-tuple conjecture would yield both consecutive-prime patterns: use a distinct prime larger than the span for each unmarked even offset, choose the progression forcing that slot composite, then apply the conjecture to the five marked linear forms. The chosen auxiliary prime cannot divide a different marked offset, and the forms remain admissible. Conversely, even infinitely many distinct k realized in the first orientation would imply infinitely many twin primes: its first gap is 2, and the following gap 2Δ+10 cannot vary at any single twin-prime start. This explains the limit of the elementary admissibility proof.

The [cross-fold seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) points to the missing marked datum at the endpoints. The separate [Vitali square-sum address differences](https://github.com/eliottcassidy2000/math/commit/0d00dcfe8a470950526bbd80c3f4fd8693260960) suggest retaining an ordered difference rather than a bag, and the [opposite frieze shears](https://github.com/eliottcassidy2000/math/commit/6a171d4d8f50a4ee9f331c19e69eb652eaee34c3) suggest explicitly swapping the marks before comparing outputs. These are design parallels only.

```js
const U=[1,7,11,13,17,19,23,29];
const good=g=>U.filter(s=>g.every(v=>{s=(s+v)%30;return U.includes(s);}));
const answer=[];
for(let x=0;x<=1;x++)for(let y=0;y<=1;y++)for(let z=0;z<=2;z++){
 if(8*x+6*y+4*z>8)continue;
 const a=2+2*x,d=a+30,v=32+2*y,b=d+v+2+2*z,c=b+v;
 const A=good([a,b,c,d]),B=good([d,b,c,a]);
 if(A.length||B.length)answer.push([x,y,z,A,B]);
}
if(JSON.stringify(answer)!=='[[0,0,2,[17],[17]]]')throw Error("mod-30 chamber");
```
