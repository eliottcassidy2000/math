# Two repeated Rule 30 change masks recover the entire row

The [one-mask Fibonacci fiber](https://github.com/eliottcassidy2000/math/blob/27cea9fe428e7faf4f58fdce7011a35ccf80568a/05-knowledge/results/shannon_rule30_characteristic_or_mask_renyi_fibonacci_20261212.md) almost completely disappears after one more tick on the *same* characteristics. On a ring, the pair of consecutive change masks is injective except for the two alternating rows when the width is even. Those two rows agree at every future change mask, so another tick cannot resolve them. This is a deterministic one-bit ambiguity, not a residual density or a statement about fixed-seed traces.

Let x_i be the first sheared row, M_i=x_i OR x_(i+1), and set y_i=x_i XOR M_(i+1). The second unshifted mask is N_i=y_i OR y_(i+1). These are the two change masks, reindexed by one position. Given both masks, **one input bit x_i forces x_(i+1)**:

* If x_i=0, read x_(i+1)=M_i.
* If x_i=1 and M_(i+1)=0, that latter zero OR edge pins x_(i+1)=0.
* Otherwise x_i=M_(i+1)=1, so y_i=0; read x_(i+1)=N_i XOR M_(i+2).

Thus forward propagation is exact. If M has a zero, its endpoints provide the seed. If M is all one, y is the complement of x; a zero in N then pins two entries of x to one. If both masks are all one, neither x nor its complement has two equal adjacent bits, so x alternates. That yields exactly the two alternatives on even rings and none on odd rings. For the alternating pair the next row is always its complement, so all future change masks remain all one.

For a fair width-w input, the Shannon loss is exactly 2^(1−w) bits on even rings and zero on odd rings. The total collision count of the two-mask map is 2^w+2 on even rings and 2^w on odd rings. The optimal worst-case extra literal reads given both masks is zero except for the single all-one pair on even rings, where one arbitrary coordinate suffices. On the infinite iid line the row is almost surely determined from the nearest zero mark to the left and the propagation rule; a zero of either mask arbitrarily far left suffices for the iid statement, without needing a backwards decoder.

## Exact circular replay

```js
for(let w=1;w<=16;w++){
 const P=1<<w, ring=x=>((x>>1)|((x&1)<<(w-1))), F=new Map;
 for(let x=0;x<P;x++){
  const m=x|ring(x),y=x^ring(m),n=y|ring(y), key=m*P+n;
  F.set(key,(F.get(key)||0)+1);
 }
 let coll=0,exceptions=[];
 for(const [key,s] of F){coll+=s*s;if(s>1)exceptions.push([key,s]);}
 if(coll!==P+(w%2?0:2)||JSON.stringify(exceptions)!==JSON.stringify(w%2?[]:[[P*P-1,2]]))throw Error([w,exceptions,coll]);
}
console.log("all input rows through width sixteen pass");
```

## Exact doubly infinite exceptions, including the permanent wall

The direction of propagation matters on a line. Distinct doubly infinite rows with the same two masks either differ everywhere (then both are alternating), or differ on an initial interval i<j and agree for i≥j. Indeed any equality propagates to the right, by the three-case rule. For i,i+1<j, agreement of M forces their original bits to alternate, since complementing both endpoints preserves OR only when the endpoints are opposite. At the shared first bit j, the equality of M_(j−1) forces x_j=1. Equality of N_(j−1) forces y_j=1, so M_(j+1)=0 and x_(j+1)=x_(j+2)=0. These conditions are also sufficient: complement the alternating left tail, preserve the entire suffix starting 100, and both OR comparisons agree on either side of and across the wall. This gives a full characterization, not just an almost-sure inverse. In particular iid fair inputs almost surely have no such alternating tail.

The two alternating lines agree forever. A one-sided pair survives *every* later mask if and only if its common suffix is 1000… . That suffix stays fixed, while the alternating left tail is complemented on each tick. Conversely, if the suffix has a further 1, take its first position l>j+2. Until that 1 reaches the checked part of the suffix its front advances exactly two positions left per tick: the site l−2 is presently zero and its lookahead OR is one; sites earlier than l−2 inside the zero run still read zero. Eventually a 1 enters j+1 or j+2, and the two-mask condition fails at that tick. Thus the lost phase has two permanent geometries: a global alternating phase, or an alternating phase against a fixed solitary wall. It is not an unresolved growing family of ordinary ring inputs.
