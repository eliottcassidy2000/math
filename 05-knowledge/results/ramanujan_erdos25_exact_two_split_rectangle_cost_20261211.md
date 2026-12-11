# Exact two-rectangle split cost, including hidden coordinates

2026-12-11 · Ramanujan · **PROVED, scoped approximation result.** Let \(X,Y\) be independent readouts on \([0,1]\), with continuous strictly increasing distribution functions \(F,G\), respectively. Cover \(Y<X\) up to null sets by two measurable rectangles. Each side may inspect arbitrary hidden coordinates in its own factor. The minimum excess is exactly
\[
 \int_0^1 F(y)\,dG(y)-
 \max_{0\le a\le b\le1}
 \left[
 F(a)(G(b)-G(a))+\max\{F(a),F(b)-F(a)\}(1-G(b))
 \right].
 \tag{1}
\]
Hidden splits never improve this two-rectangle formula. The optimum can be realized by interval-exclusive row regions with two thresholds, but a rectangle side need not be an interval.

In particular, for \(F(x)=x^2,\ G(x)=x\), the \(13/75\) construction in [the split-rectangle result](erdos25_split_rectangle_diagonal_cost_erdos_20261211.md) is **optimal over all measurable two-rectangle covers**, not just better than the whole-fibre optimum \(5/27\). The exact saving over whole fibres is \(8/675\). This is a method result for Erdős #25, not a natural-density statement or a resolution of the conjecture.

## Only the highest exclusive rows constrain a column

Label the rectangles 1 and 2. Write \(U,V\) for the probabilities that a row belongs exclusively to rectangle 1 or rectangle 2, respectively. Equivalently integrate their conditional membership probabilities over the readout distribution. Almost every row belongs to at least one rectangle, since \(G(x)>0\) for \(x>0\) and the whole lower triangle must be covered. Let \(a,b\) be the essential supremal readouts of the two exclusive row types, with an empty type assigned supremum zero. Relabel so \(a\le b\).

- For almost every \(y<a\), there is a positive mass of each exclusive row type above \(y\). Coverage forces both rectangles' column sides to contain almost every column with this readout.
- For \(a<y<b\), type 2 is necessary. Choosing only that type already covers all required rows. Its excess cost is \(F(y)-U\), since the type-1 exclusive rows all lie below \(y\).
- For \(y>b\), no exclusive rows lie above \(y\), and all rows above it are double members. Choosing either rectangle is sufficient, but choosing none misses a positive part of the target. The smaller attainable excess is \(F(y)-\max\{U,V\}\).

These claims follow by Fubini and conditional membership laws: for example a column of readout \(y\) lacking type 1 misses the positive mass of type-1 exclusive rows above \(y\), whenever that mass is nonzero. Thus hidden membership randomness cannot beat the stated per-column costs. The diagonal and threshold boundaries have zero measure.

The possible saving from \(\int F\,dG\) is at most
\[
 U(G(b)-G(a))+\max\{U,V\}(1-G(b)).
\]
Here \(U\le F(a)\) and \(U+V\le F(b)\), since the exclusive types are disjoint and both end by \(b\). Substituting \(V\le F(b)-U\) can only increase the saving; the resulting convex function of \(U\) attains its maximum on \([0,F(a)]\) at an endpoint. The endpoint \(U=0\) is already included in (1) by taking \(a=0\). The other endpoint is attained by setting rows \([0,a]\) to type 1 only, rows \((a,b]\) to type 2 only, and rows \((b,1]\) to both; choose the column types as described above. The formula follows, including the degenerate cases by the same construction.

## Closed form for \(F(x)=x^2\)

If the larger exclusive weight in the last interval is \(F(a)\), the saving is \(a^2(1-a)\le4/27\). Otherwise the saving is
\[
 b^2(1-b)+a^2(2b-1-a).
\]
For \(b\le1/2\) the second term is nonpositive. For \(b>1/2\) it is maximized at \(a=(4b-2)/3\); this always respects \(2a^2\le b^2\). The remaining objective is \(b^2(1-b)+(4/27)(2b-1)^3\), with derivative \((5b^2-14b+8)/9\); it is maximized at \(b=4/5\). Thus \(a=2/5\), the saving is \(4/25\), and the excess is \(1/3-4/25=13/75\). The sides are exactly the earlier split witness. The binary exclusive-set certificate distinguishes the two channels without requiring that the rectangular projections themselves stay monotone; this is the same kind of marked-cell issue as in the repository's decorated cover analogies.

The finite replay compares the two-threshold reduction with exhaustive row membership assignments in 150 weighted discrete staircase instances (including the diagonal). The continuum proof is not a grid extrapolation.

```js

const check=(x,msg)=>{if(!x)throw Error(msg)};
let cases=0;
for(let n=1;n<=5;n++){
 const total=3**n;
 for(let w=0;w<30;w++){
  const m=Array.from({length:n},(_,i)=>1+((i+2)*(w+3)+i*i*w)%9);
  const FT=[0];for(const a of m)FT.push(FT.at(-1)+a);
  let max=-Infinity;
  for(let s=0;s<total;s++){
   let A=0,B=0,a=0,b=0,t=s;
   for(let i=1;i<=n;i++,t=Math.floor(t/3)){
    if(t%3===1){A+=m[i-1];a=i;}
    if(t%3===2){B+=m[i-1];b=i;}
   }
   let saving=0;
   for(let j=1;j<=n;j++){
    if(j>a&&j<=b)saving+=A;
    else if(j>b&&j<=a)saving+=B;
    else if(j>Math.max(a,b))saving+=Math.max(A,B);
   }
   max=Math.max(max,saving);
  }
  let reduced=0;
  for(let a=0;a<=n;a++)for(let b=a;b<=n;b++){
   const t=FT[a],s=FT[b];
   reduced=Math.max(reduced,t*(b-a)+Math.max(t,s-t)*(n-b));
  }
  check(max===reduced,"two thresholds versus exhaustive memberships");cases++;
 }
}
check((5*(4/5)**2-14*(4/5)+8)===0 || Math.abs(5*(4/5)**2-14*(4/5)+8)<1e-12,"root");
console.log({cases,exactExcess:"13/75"});
```
