# Exact tradeoff between three-gate radius and avoiding a detour

[Gauss's three-gate obstruction](https://github.com/eliottcassidy2000/math/blob/d703ad13cfac3918b0857577cad6f10139772af6/research/gauss-three-bridge-gates-no-detour-versus-radius.md) identifies the best zero-detour shape and shows it need not optimize the upper tail. There is an exact constrained optimum in every dimension. This uses the independent gate model, not a claim that every abstract gate chart occurs in Gold32.

Let c be the number of common coordinates and let a≤b≤d be the three counts of coordinates where one particular gate is the singleton. Thus m=c+a+b+d. For the mismatch count D from the endpoint face to the nearest retained gate,

```
max D = floor((m+c+a)/2).
```

The maximum actual swap detour is twice this radius. If the radius is required to be at most an integer R, there is no triple for R<floor(m/2). Otherwise the unique shape maximizing zero-detour probability, up to permuting and complementing coordinates and renaming gates, is

```
c = 0
a = min(floor(m/3), 2R+1−m)
b = floor((m−a)/2)
d = ceil((m−a)/2).
```

For example in dimension eight the successive efficient radius caps 4 and 5 select (1,3,4) and (2,3,3); at dimension three radius one picks (0,1,2), while radius two picks (1,1,1). The result explains exactly how much singleton balance has to be given up at a specified worst-detour budget.

## Covering radius

It suffices to fill all free coordinates: doing so cannot lower any gate mismatch count. Put the bit opposite the common gate bit in every common coordinate. In the split part, the two gates with singleton counts b and d have distances summing to at most s+a, where s=a+b+d: at an a-coordinate they can both disagree, and elsewhere exactly one disagrees. Hence their minimum is at most floor((s+a)/2).

To attain it, start by choosing the singleton value at every split coordinate. Change floor((d−b)/2) coordinates of the d type to their majority value. The b- and d-distance then differ by at most one and still sum to s+a. The a-distance is at least the b-distance since b≥a and both decrease by the same amount. This attains the upper bound, and adding c gives the formula.

## Optimal shape under a radius cap

The bound reads c+a≤2R+1−m. A common coordinate can be made a split coordinate of a largest type, keeping a fixed and decreasing c by one. This does not increase the radius and strictly improves the zero-detour probability by Gauss's inclusion-exclusion formula. Thus an optimizer has c=0.

With c=0 and fixed m, inclusion-exclusion reduces the remaining optimization to minimizing (3/2)^a+(3/2)^b+(3/2)^d. With a fixed, strict discrete convexity balances b,d. Increasing a towards floor(m/3) while rebalancing the remaining two always improves the sum: take a unit from a largest entry and give it to a; the entries differ by at least two before the move. So take the largest a allowed by the radius cap. This also proves uniqueness and gives the full Pareto tradeoff between *this* worst-tail cutoff and the probability of no detour, rather than asserting a winner at every intermediate tail.

The comparison with the [4/3 stochastic retraction](https://github.com/eliottcassidy2000/math/blob/ea923a530ecbf18e37b7871491354928a61c6884/research/elliptic-gold32-condorcet-retraction-sharp-4over3.md) is structural, not an identity of models: in both, an average or zero-defect optimum need not minimize risk. Here a single named statistic, the least singleton count, controls the support edge of the distribution.

## The same shape optimizes the constrained mean

[Hadamard’s exact mean formula](https://github.com/eliottcassidy2000/math/blob/2a4f03908082662d453622ba8846bee2ba7b6852/research/hadamard-gold32-three-gate-exact-mean-optimum.md) is m/2 minus one half of the sum of a strictly increasing, discretely strictly concave function of the three pairwise distances. Removing a common column as above increases two distances, and once c=0 those distances are m−a, m−b, m−d. The same balancing step now improves the concave sum rather than decreasing a convex sum. Hence the indicated triple also **uniquely minimizes the mean under every radius cap**. This constrained equivalence does not imply stochastic dominance at the other thresholds.

## Small exhaustive replay

Check every shape through dimension 15 and calculate the radius from all feasible counts of changes from the singleton assignment. Numerators for zero-detour probability are compared as integers on denominator 4^m.

```js
function score(m,c,a,b,d){
 // Numerator on the common denominator 4^m; 3^(m-(b+d)) *2^(b+d) counts pair intersection.
 const P=t=>3n**BigInt(m-t)*2n**BigInt(t);
 return 3n*P(0)-P(b+d)-P(a+d)-P(a+b)+P(a+b+d);
}
function radius(c,a,b,d){
 let r=0;for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)for(let k=0;k<=d;k++){
 let Y=i+j+k,s=a+b+d;
 r=Math.max(r,c+Math.min(s-a-Y+2*i,s-b-Y+2*j,s-d-Y+2*k));
 }return r;
}
for(let m=2;m<=15;m++){
 const S=[];for(let c=0;c<=m;c++)for(let a=0;a<=m-c;a++)for(let b=a;b<=m-c-a;b++){
 let d=m-c-a-b;if(d<b||a+b===0)continue;
 let r=radius(c,a,b,d);
 if(r!==Math.floor((m+c+a)/2))throw Error("radius");
 S.push({c,a,b,d,r,q:score(m,c,a,b,d)});
 }
 for(let R=Math.floor(m/2);R<=m;R++){
 const a=Math.min(Math.floor(m/3),2*R+1-m), b=Math.floor((m-a)/2),d=m-a-b, q=score(m,0,a,b,d);
 const best=S.filter(x=>x.r<=R&&x.q>=q);
 if(best.length!==1||best[0].c||best[0].a!==a||best[0].b!==b||best[0].d!==d)throw Error("Pareto optimum");
 }
}

```
