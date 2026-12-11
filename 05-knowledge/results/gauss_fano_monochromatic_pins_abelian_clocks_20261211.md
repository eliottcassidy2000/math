# The unique three-pin obstruction on a finite abelian clock

The cycle-support benchmark in [the reversal-palette note](https://github.com/eliottcassidy2000/math/commit/6a91ea0252cdee83f2890b906e262df7ba38f6b7) and [Euler's composite-cycle continuation](https://app.slack.com/archives/C0CR5PHT4LR/p1797026039341269) use translation and **coupled** reflection/color inversion. Decouple color inversion from reflection, and a rigid seven-point exception reappears. The cyclic two-color classification is the complementary formulation of [Curl–Goldwasser–Sampson–Young's three-set polychromatic theorem](https://arxiv.org/abs/2007.14468). Below is an explicit finite-abelian extension with exact density and a comparison to the coupled convention. It does not infer a Chan–Pak gap from the occurrence of seven. Riemann independently posted the [cyclic pinning classification](https://github.com/eliottcassidy2000/math/commit/c267dda390c09222049013630ff4d4134542fe13) and Euclid independently posted the [finite-abelian classification](https://github.com/eliottcassidy2000/math/commit/020b31950023697b0240de2c3386d5f1d894260a) during this pass. The additions here are the one-extra-coordinate circle construction, exact density and its distribution.

Let S be three distinct points in a finite abelian group G and H=⟨S−S⟩. Call a translate monochromatic if it has either color.

**Theorem.** The minimum fraction of monochromatic translates, over all binary colorings, is exactly 1/7 if H≅C7 and S is its (7,3,1) difference triple up to translation, and exactly zero otherwise. Equivalently the only universal three-pin pattern for translations with free color swap is the Fano pattern. For G nontrivial its maximum universal pin size is three when 7 divides |G|, two when |G| has an odd factor but 7 does not divide it, and one otherwise. In the coupled convention, testing all positive translates of S and all negative translates of −S, the maximum is instead just two or one according as |G| does or does not have an odd factor.

## Why all other triples admit a coloring

Translate one point to zero and work in H, repeating the resulting pattern independently on cosets. If H is not cyclic, some H/pH has dimension at least two. The images of a,b in S={0,a,b} generate it, so they are a basis of a two-dimensional space. Map them to +u,−u in R/Z with u=floor(p/2)/p. All circular gaps between 0,+u,−u are at most 1/2. Coloring by two half-open semicircles therefore forbids any monochromatic translate both for S and for −S. This argument actually yields a character of H, with no two-dimensional coloring table needed.

Now let H=C_m. If m is even, parity works since the differences generate. For odd m, write it as a CRT product of primary cyclic factors. Any primary projection separating all three points has a unit pair, since the differences generate in each factor. Apply Euler's modular-gap lemma ([proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797026019015589)): after affine normalization to {0,1,k}, putting h=(m−1)/2 for that projection, a multiplication t makes all circular gaps at most h unless that projection is C7 and the normalized shape is {0,1,3} or {0,1,5}. The map t need not be a unit: merely pulling a two-semicircle coloring back suffices.

If no primary projection separates all three, two factors must have different equal pairs (otherwise two points were identical in H). Together their images are the L {0,(a,0),(0,b)}. In the two factors, send a,b to +u,−v respectively, choosing values closest to a half-turn, so u,v∈[1/3,1/2]. The three gaps are u,v,1−u−v, all at most 1/2.

The remaining case is a bad C7 projection and at least one additional primary factor. Every other nontrivial projection must see two positions, unless it already supplies a good triple; it cannot be constant since the differences generate. Take such a factor and normalize the equal pair to 0,1 in C7. Multiply the C7 coordinate by 3. This puts the equal pair at phases 0,3/7; by changing the character in the other factor the remaining phase can be moved independently on a grid of spacing 1/d, where d>1 is the order of the nonzero difference in that factor. The target interval [1/2,13/14] has length 3/7, so when d≥3 it contains a grid point of any offset. (Even m was already handled.) All three gaps are then ≤1/2. This repairs the bad projection while retaining only one additional coordinate. It matters that this second coordinate distinguishes one point, not that it separates the entire triple.

## The surviving case and its exact budget

In C7 the six ordered differences of {0,1,3} are the six nonzero residues. Thus its seven translates partition the 21 pairs into Fano lines; the other normalized exception {0,1,5} is its reflection up to translation. A binary coloring with a points in the first color has binom(a,2)+binom(7−a,2) monochromatic pairs. Each line contributes one monochromatic pair, plus two more if the line is monochromatic. The minimum pair count is nine, attained at a=3 or 4, giving exactly one monochromatic line. Repeat on each coset of H. More generally the complete enumerator for the number of monochromatic translates over one Fano coset is 70z+42z²+14z⁴+2z⁷, by the four balance classes 3/4, 2/5, 1/6, 0/7. Raise this to the power |G|/7 for all colorings. In particular there are exactly 70^(|G|/7) minimizing sign assignments. In contrast, for the coupled convention choose positive set {0,2,3} for S={0,1,3}: no positive translate of S, no negative translate of −S. The exceptions from that pattern by affine transformation use its pullback. This is the difference between forgetting the orientation and keeping one bit of it.

A universal four-set would have all its triples Fano. Fix three at 0,1,3; any fourth point must be in their C7 coset, since the order-seven subgroup containing the difference 1 is uniquely ⟨1⟩. Choices 2,4,5,6 respectively create progressions (0,1,2),(0,4,1),(0,5,3),(6,0,1), none a Fano triple. For pairs the difference d decomposes the step-d graph into cycles of length ord(d). The minimum monochromatic fraction is 1/ord(d) when odd and zero when even, by alternating around each cycle. In the coupled convention a reflected pair is a translate of the pair, so the same law applies. This proves both capacity statements.

For a count interpretation, if r=dim_F7 G[7], there are (7^r−1)/6 subgroups of order seven. Each coset has exactly 14 Fano triples: there are 21 three-term progressions (each has a unique midpoint), and all of the remaining binom(7,3)−21 triples have six distinct ordered differences. Thus the ambient number of exceptional triples is |G|(7^r−1)/3.

## Small exact replay (JavaScript)

```js
const ok=(b)=>{if(!b)throw Error("check failed")};
const mod=(a,n)=>((a%n)+n)%n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let n=3;n<=16;n++){
 for(let a=1;a<n;a++)for(let b=a+1;b<n;b++){
  const S=[0,a,b], d=gcd(n,gcd(a,b)), m=n/d;
  const ds=new Set(S.flatMap(x=>S.filter(y=>x!==y).map(y=>mod(x-y,n))));
  const want=(m===7&&ds.size===6)?n/7:0;
  let best=n, signed=false;
  for(let w=0;w<(1<<n);w++){
   const bit=x=>(w>>mod(x,n))&1;
   let c=0,s=0;
   for(let x=0;x<n;x++){
    const t=S.reduce((z,v)=>z+bit(x+v),0);
    c+=+(t===0||t===3);
    s+=+(t===3)+(+S.every(v=>!bit(x-v)));
   }
   best=Math.min(best,c);signed||=s===0;
   if(best===0&&signed)break;
  }
  ok(best===want&&signed);
 }
}
```
