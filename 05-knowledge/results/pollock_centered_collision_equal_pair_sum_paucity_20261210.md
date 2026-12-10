# A cubic bound for centered five-term collisions with one common pair sum

2026-12-10. This removes another substantial integer sector of the balanced Pollock five-against-five collision problem: it can contain pairs of quintets with **no shared entry**, and is detected by a common sum of two entries instead. It is separate from the exact quartic diagonal and from the shared-entry paucity bound.

Let A,B be distinct integer multisets of five entries each, in [−R,R], each with sum zero and with equal sums of squares and cubes. Suppose there is a pair of entries of A with the same sum s as some pair of entries of B. Then

    # such unordered multiset collisions = O_ε(R^(3+ε)).

For a fixed s the bound is O_ε(R^(2+ε)). These estimates are uniform without primitivity, positivity of a difference direction, or a chosen canonical matching; they therefore hold in the canonical definite charts as well. A mark with pair sum s is equivalently a complementary triple-sum mark at −s. The cubic bound also applies after summing over all possible marks. It does not bound the unmarked sector.

## Turning the marked triples into a product equation

Mark the two pairs, let their common sum be s, and call their complementary triples X and Y. Each triple sums to −s. A pair u,v of sum s satisfies
```
u³+v³ = (3s/2)(u²+v²)−s³/2.
```
Hence subtracting (3s/2) times the square equation from the cube equation cancels both marked pairs. With e₂,e₃ the elementary symmetric functions of a triple of sum −s, its remaining statistic is a constant depending on s plus 6s e₂+3e₃. This is equivalent to the exact product identity
```
∏_(x in X)(x+2s) = ∏_(y in Y)(y+2s) = P.
```

If P is nonzero, then for fixed s there are O(R²) first triples, because the third entry is forced by the first two. Their nonzero products have magnitude O(R³); each gives O_ε(R^ε) possibilities for the second triple by ordered signed factorization. Write u for the difference of the first marked pair and v for the difference of the second. The squared-sum equation reduces to
```
u²−v²=2(∑_(y in Y)y²−∑_(x in X)x²).
```
If the right side is zero, the two marked pairs are identical as multisets, so the first three moments of the triples agree; Newton's identities then make the entire collision diagonal. Otherwise the right side has size O(R²) and (u−v)(u+v) gives only O_ε(R^ε) choices for the two marked pairs. This proves the bound in the nonzero-product sector. The scale R^ε may be split between the two divisor bounds.

If P=0, both complementary triples contain −2s. Remove that common entry; the four entries left on each side comprise two pairs of sum s. In their two gap coordinates the remaining square constraint reads u₁²+u₂²=v₁²+v₂², and also suffices for the cube constraint by the pair identity. For each first gap pair there are O_ε(R^ε) second pairs by the elementary two-square divisor bound (or unique factorization in Z[i]); the zero radius contributes just one. There are O(R²) first pairs, so this exceptional marked sector has the same bound. Finally there are O(R) possible s. Counting marks can only increase the bound by a fixed factor per collision.

## Small-scale placement

An example with no common entry is A=(−9,−7,2,4,10), B=(−10,−4,−2,7,9). Each has sum zero, square sum 250 and cube sum 0. The two possible pair-sum marks shared by these lists are −3 and 3. For example at s=3, use the pairs (−7,10) and (−4,7); the adjusted complementary products are (−3)·8·10 and (−4)·4·15, both −240.

Here is an exact enumeration of sorted quintets (including repeated entries); a collision is an unordered pair of distinct multisets. In the nonsharing columns no entry occurs in both lists.
```
R     all off-diagonal   no shared entry   no shared entry but common pair sum
10           59                 4                         4
20          922               167                       161
35         7374              2064                      1801
```
The ratios are finite observations, not asymptotic extrapolations. An unmarked nonsharing example is A=(−18,−7,−1,10,16), B=(−19,−5,2,4,18). Thus a proof for all genuinely off-diagonal points still needs a mechanism outside this sector.

For reproducibility:
```js
function count(R) {
  const buckets=new Map; let total=0, disjoint=0, marked=0;
  const sums=x=>new Set(x.flatMap((v,i)=>x.slice(i+1).map(z=>v+z)));
  for(let a=-R;a<=R;a++) for(let b=a;b<=R;b++)
    for(let c=b;c<=R;c++) for(let d=c;d<=R;d++){
      const e=-a-b-c-d;
      if(e<d||e>R) continue;
      const A=[a,b,c,d,e], key=[2,3].map(k=>A.reduce((z,x)=>z+x**k,0)).join(",");
      const prior=buckets.get(key)??[], AS=sums(A);
      for(const B of prior){
        total++;
        if(B.some(x=>A.includes(x)))continue;
        disjoint++;
        if([...sums(B)].some(x=>AS.has(x)))marked++;
      }
      prior.push(A);buckets.set(key,prior);
    }
  return [total,disjoint,marked];
}
for(const R of [10,20,35]) console.log(R,count(R));
```

The mark refines the [quartic exact diagonal subtraction](https://github.com/eliottcassidy2000/math/commit/6ca7b34b34c11dd67221a1116314bdaec9c83d36) by removing a sector on the cubic scale even without a literal shared entry. Compare [Wooley's cubic paucity discussion](https://www.math.purdue.edu/~twooley/publ/mcvin3.pdf) for the classical shared-entry reduction. No bound on the remaining unmarked integer error is inferred.
