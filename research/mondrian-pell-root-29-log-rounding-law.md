# Prime-29 pruning of the minimum-gap Pell clock, in log area

The [affine exact-29 mark](https://github.com/eliottcassidy2000/math/blob/659f81e75d0c653e77940661b19f1e9e4d9b0ed3/research/mondrian-prime-frontier-two-deletion-rounding-law.md) directly prescribes v₂₉(a)=1, v₂₉(b)=0 on multipliers a,b. Since a=x²,b=y² here, literal v₂₉(a)=1 is impossible. The square version below marks the *roots*: v₂₉(x)=1, v₂₉(y)=0, equivalently multiplier valuations 2 and 0.

Write K=184800, d=672x²−275y², α=√672 x+√275 y, and ε=202119548401+470172621√K. The [complete minimum-gap census](https://github.com/eliottcassidy2000/math/blob/b8ef0c36bb9c2d1ba6a67b27983a6fd0e526aab3/research/mondrian-square-stretch-pell-frontier-infinite-minimum-gap-interruptions.md) gives two orbits at norm −32 (physical gap 768), seeded by (87,136) and (−87,136). Both orbits are eventually positive, and all positive points at this norm are strict.

**Exact marks.** Each orbit loses exactly one index in 29: j≡7 on the positive-root seed, and j≡22 on the negative-root seed. The integer transformation has diagonal coefficient 1 and off-diagonal parameter 638=22·29 modulo 29². Thus for these seeds, y stays fixed mod 29² and x changes by the fixed step 275·638·136 of valuation one. Starting with x=±87, the excluded index is exactly the unique zero of x mod 29² in each orbit. The two omitted checkpoints are nonadjacent.

**In log area they would be equally spaced without the prime mark.** Set A±=136√275±87√672. Their product is 32, and A+/A−=A+²/32=317899+(1479/2)√K=√ε by squaring. The scale product satisfies (xy)²=(α²−d²/α²)²/(16K). Along an orbit its log therefore equals 4j log ε+4 log A±−log(16K)+o(1). The two asymptotic phases are separated by exactly H=2 log ε. The union in the 29-period is a uniform lattice of 58 index checks before deleting the two marked ones. After deletion its limiting log gaps are **54 of H and two of 2H**, in period 58H. Thus the log-budget backoff has limiting tail

    [54(H−z)_+ + 2(2H−z)_+] / (58H)

and mean 31H/58 ≈28.5684; its maximal limiting gap is 2H. Here backoff means log budget minus log actual scale product at the last affordable marked **minimum-gap** checkpoint. Choose log budget uniformly in a long interval to get the stated limit: each gap g contributes length (g−z)_+ to the tail, and the exponentially vanishing shifts of the actual checkpoints do not affect the limit.

## The marked global frontier still has interruptions

The seed (29,45) has norm +8277 and is coprime. On its forward orbit precisely j≡15 is excluded by the root mark, by the same modular step calculation. The earlier norm −347 seed (7,11) never passes because its horizontal root stays a unit mod 29. The new seed has base α between 1490 and 1510, strictly between A− and A+. For all sufficiently large j avoiding 7,15,22 mod 29, its budget lies between those two marked norm −32 checkpoints. It has larger score α/√|d| than A−/√32, so it wins over every affordable marked minimum-gap drawing at its budget and up to the next marked minimum checkpoint. The score test is the [exact proportional-aspect comparison](https://github.com/eliottcassidy2000/math/blob/b8ef0c36bb9c2d1ba6a67b27983a6fd0e526aab3/research/mondrian-square-stretch-pell-frontier-infinite-minimum-gap-interruptions.md). Only finitely many iterates can meet any of the finite shape-excluded ratios: along a fixed nonzero norm the scale ratio changes strictly with α. Thus these are infinitely many genuine marked interruptions, not an optimality claim for norm +8277 or a distribution theorem for the unrestricted optimum.

```js
const K=184800n,A=202119548401n,B=470172621n;
if((635798n**2n+K*1479n**2n)/4n!==A || 635798n*1479n/2n!==B)
  throw Error("half phase");
const mod=x=>(x%841n+841n)%841n;
for(const [a,b,bad] of [[87n,136n,7],[-87n,136n,22],[29n,45n,15]]){
  let x=mod(a),y=mod(b); const missed=[];
  for(let j=0;j<29;j++){
    if(x%29n || x===0n || !(y%29n))missed.push(j);
    [x,y]=[mod(A*x+275n*B*y),mod(672n*B*x+A*y)];
  }
  if(missed.join()!==String(bad)||x!==mod(a)||y!==mod(b))
    throw Error("marked return");
}
```
