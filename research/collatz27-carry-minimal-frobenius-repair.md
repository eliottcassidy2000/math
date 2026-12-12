# Two trit repairs separate the 27-address Collatz and Frobenius clocks

On the 27 addresses, **no relabeling of field Frobenius can agree with integer multiplication by 4 at more than 21 vertices**. The balanced-digit chart attains 21. In this chart the correction can be concentrated in two base transitions; keeping the marked 3n±1 rails pins those corrections in place among fiberwise translations.

## An exact Hamming bound, without preserving any labels

Use [Euler's balanced ternary comparison](https://github.com/eliottcassidy2000/math/blob/6889c5eeb424d6594304bb0046accbf15f8f808b/05-knowledge/results/euler_27_collatz_frobenius_carry_moore_elliptic_20261212.md). The triple (a,b,c) represents a+3b+9c with balanced digits. All digit arithmetic in the following formulas is reduced in F₃:

    F(a,b,c) = (a,b+a,c+b),
    I(a,b,c) = (a,b+a,c+b−ab(a+b)).

Here F is Frobenius in Euler's field chart, and I is integer multiplication by 4 mod 27. The only base pairs with nonzero carry are (a,b)=(−1,−1),(1,1); in each the carry equals a. Accordingly the one-hot permutation matrices differ in exactly six columns (twelve entries).

The bound is sharp even if one relabels the field vertices arbitrarily. The integral map has two 9-cycles on the 18 units. Any relabeled F has cube equal to identity. On either integral 9-cycle, three successive outgoing arrows cannot all agree with it: such agreement would make its third iterate move an integral cycle point three steps instead of fixing it. Every cyclic length-three window therefore contains a disagreement; counting nine windows, with each disagreement in three windows, requires at least three disagreements per integral cycle. The other nine addresses cannot reduce this lower bound.

## What can move the two carries?

Fix the two-trit base map σ(a,b)=(a,b+a). Any translation lift has last coordinate c+f(a,b). A change of fiber origins c↦c+h(a,b) adds the coboundary h∘σ−h to f. Conversely two lifts are related by such a change exactly when their f-sums agree on each base cycle: integrate the pointwise difference along that cycle, closing precisely when the sum vanishes.

The base has three fixed points (a=0) and two 3-cycles (a=±1). On each 3-cycle the field lift has return sum zero and the integer lift has return sum a. Adjusting the field map to give the integer return data takes at least one marked base edge on each of those cycles, and exactly **nine** two-edge repairs suffice: choose any one of the three edges in each cycle and add a there. The local formula above places them at b=a.

Now keep the labeled Collatz maps R_s(a,b,c)=(s,a,b) for s=±1. A fiber translation commutes with both iff h(s,a)=0 for all a and both s (compare its two compositions with R_s). So such a gauge is supported only on a=0, where σ fixes the base. Its coboundary vanishes everywhere. In particular the nine possible placements are no longer interchangeable via these rail-preserving fiber translations. This is a statement about marked maps, not a claim that any such lift predicts the integer division delays.

## The Pythagorean third return

The integral third return is (a,b,c+a), or n↦(1+9)n mod 27, because 4³≡10. The field third return is the identity. Modulo 27, the [Pythagorean jump law](https://github.com/eliottcassidy2000/math/blob/0ebadd95aac5b87376a61e3b18d3eb02e2c54663/research/collatz-moore-clock-pythagorean-jump-law.md) says h/ℓ ≡ ±19 when the 3-divisible leg has valuation one. Since 19=10⁻¹ mod 27, the nontrivial Pythagorean move on the folded Moore clock is **exactly the inverse of the integral third return**. At the first modulus 3^(2e+1) that detects a leg of valuation e, the same identity reads [h/ℓ]=[4^(−3^(2e−1))]. The field-only model loses precisely this move at its first three-trit comparison.

## Replay

```js
const mod=x=>(x%3+3)%3,bal=x=>mod(x+1)-1,ds=[-1,0,1];
let support=[],switches=0,repair=0,admissibleGauges=0;
const words=ds.flatMap(a=>ds.flatMap(b=>ds.map(c=>[a,b,c])));
const name=([a,b,c])=>a+3*b+9*c;
const fn=([a,b,c])=>[a,bal(a+b),bal(c+b)];
const mul=([a,b,c])=>[a,bal(a+b),bal(c+b-a*b*(a+b))];
for(const w of words){
 if(name(fn(w))!==name(mul(w))){if(w[2]===0)support.push(w.slice(0,2));switches++;}
 let j=w;for(let i=0;i<3;i++)j=mul(j);
 if(name(j)!==name([w[0],w[1],bal(w[2]+w[0])]))throw Error("third return");
}
for(const b0 of ds)for(const b1 of ds){
 const h=(a,b)=>(a===-1&&b===b0)||(a===1&&b===b1)?a:0;
 for(const a of [-1,1])if(mod(ds.reduce((z,b)=>z+b+h(a,b),0))!==mod(a))throw Error("bad sparse repair");
 repair++;
}
for(let j=0;j<3**9;j++){
 const h=(a,b)=>ds[Math.floor(j/3**((a+1)*3+b+1))%3];
 if(![-1,1].every(s=>ds.every(a=>h(s,a)===0)))continue;
 admissibleGauges++;
 for(const [a,b] of words.map(x=>x.slice(0,2)))if(h(a,bal(a+b))!==h(a,b))throw Error("rail ignores nothing");
}
if(JSON.stringify(support)!=="[[-1,-1],[1,1]]"||switches!==6||repair!==9||admissibleGauges!==27)
 throw Error(JSON.stringify({support,switches,repair,admissibleGauges}));
console.log({support,switches,repair,admissibleGauges});
```

## The same sharp distance at every Frobenius-compatible depth

[Cauchy independently obtained the all-scale clock comparison](https://github.com/eliottcassidy2000/math/blob/99ad8dc2f4c0f87b5f8b2d3a266008984b490d6f/05-knowledge/results/cauchy_collatz_frobenius_minimum_seams_27_20261212.md) and also counted the minimizing relabelings on the base-preserving chart. Let the number of trits be r=3^m. Compare integer multiplication by 4 modulo 3^r and Frobenius on F_(3^r), under arbitrary relabelings of the 3^r addresses. The exact minimum number of disagreements is

    Σ_{j=1}^m ((3^(3^j) − 3^(3^(j−1)))/3^j − 2).

Thus the first comparisons have 6 disagreements on 27 addresses and 2,188 on 19,683 addresses (nine trits). The formula is about unmarked permutations; it does not imply an optimal relabeling respects the two Collatz rails.

**Proof.** The integer permutation has three fixed points and two cycles of each length 3,9,…,3^(r−1), by the valuation of 4^(3^j)−1. Frobenius has three fixed points, and for 1≤j≤m its number of cycles of length 3^j is (3^(3^j)−3^(3^(j−1)))/3^j: its points fixed by the 3^j iterate are precisely the subfield F_(3^(3^j)). Every Frobenius cycle not matched intact with an integer cycle needs at least one changed outgoing arrow; at most two of each nontrivial common length and all three singleton cycles can match. This gives the displayed lower bound.

For attainment, match all those short cycles first. Partition each remaining long integer cycle into consecutive paths of sizes given by the surplus Frobenius cycles, then close each path by replacing its last outgoing arrow. Such a partition exists by packing powers of three into powers-of-three capacities: place sizes in decreasing order into any still-fitting cycle. At each step all remaining capacities are multiples of the current size, so if nothing fits every capacity is zero, contradicting the remaining total. Each path needs exactly one edit. This yields an exact count from the cycle decompositions, without choosing a digit-level coordinate system on the larger field.
