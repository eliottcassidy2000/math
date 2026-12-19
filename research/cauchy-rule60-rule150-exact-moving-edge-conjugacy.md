# Rules 60 and 150 have conjugate affine edge clocks, not identical geometry

The [right-moving edge census](https://github.com/eliottcassidy2000/math/blob/ee2eded5d195daab2e6d3cf58510d7d7248fb4d8/research/hardy-elementary-rule-singleton-moving-edge-period-census.md) found equal prefix periods for Rule 60 and Rule 150. In fact their full finite-depth linear dynamics are conjugate by one depth-compatible change of coordinates. This is a public additive control, not a claim about Rule 30 or a fixed spatial center.

Write one inward spatial step as z. The Rule 60 and Rule 150 multipliers are M=1+z and N=1+z+z², respectively, in F₂[[z]]. The map

    C(f)(z) = f(z+z²)

satisfies C(Mf)=N C(f). It fixes the public singleton f=1, and is invertible at every finite prefix by substituting z+z²+z⁴+z⁸+⋯: the latter series plus its square is exactly z. It is triangular with ones on the diagonal and preserves the first nonzero depth of every difference. Compare [the stationary Rule 90 dyadic boundary packets](https://github.com/eliottcassidy2000/math/blob/ab7fad144af0bfd2ee0902bbfe0a838fb8c126be/research/cauchy-rule90-stern-dyadic-strip-census.md): a moving affine edge gives a single conjugacy at all times; a fixed observation has a different geometry and need not give such a clock.

## Exact first distinction, including arbitrary seeds

For any nonzero public initial prefix with first occupied depth r, two times t≠u with nonnegative indices first disagree at depth

    r + 2^v₂(|t−u|)     in Rules 60 and 150,
    r + 2^(1+v₂(|t−u|)) in Rule 90.

If a finite prefix stops before that depth, it cannot distinguish the two times. Indeed for a multiplier whose first nonconstant term is z^d (d=1 or 2 here), its 2^v-th power has first nonconstant term z^(d·2^v) by Frobenius. An odd further power retains that term. Multiplying by the common earlier update and the seed adds precisely r. This gives the exact dyadic prefix tree of clock times, not merely its level sizes or maximum period.

## One match in prefix distance does not preserve the live-cell count

At depth k=2^(m+1)−2 with m≥1, the largest forward image of a single occupied cell under C has exactly 2^m live cells. The unique maximizing source is depth j=2^m−1. Indeed

    C(z^j)=z^j(1+z)^j

has at most 2^popcount(j) terms, capped by 2^m for j≤k; the first j with m set bits is 2^m−1. At that j all terms fit, ending at depth 2j=k. Any larger j with m set bits loses the last term at 2j; one with fewer bits cannot attain 2^m. Thus the conjugacy preserves the first point of discrepancy exactly while it can spread a single discrepancy across a linear fraction of the prefix. This distinguishes clock equivalence from live-cell or clipped-word equivalence.

## Integer-polynomial replay

```js
const C=(f,k)=>{
 const mask=(1n<<BigInt(k+1))-1n; let p=1n,r=0n;
 for(let j=0;j<=k;j++){if((f>>BigInt(j))&1n)r^=p;p=((p<<1n)^(p<<2n))&mask;}
 return r;
};
function wt(x){let a=0;while(x){x&=x-1n;a++;}return a;}
for(let m=1;m<=8;m++){
 const k=2**(m+1)-2, q=1n<<BigInt(k+1); let max=0,at=[];
 for(let j=0;j<=k;j++){
  const f=1n<<BigInt(j),r=C(f,k),d=wt(r);
  if(C((f^(f<<1n))&(q-1n),k)!==((r^(r<<1n)^(r<<2n))&(q-1n)))throw Error("conjugacy");
  if(d>max){max=d;at=[]}if(d===max)at.push(j);
 }
 if(max!==2**m||String(at)!==String(2**m-1))throw Error([m,max,at]);
}
```
