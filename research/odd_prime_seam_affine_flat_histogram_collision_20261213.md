# Odd-prime seam masks can agree on every named flat

The [binary four-point inverse](https://github.com/eliottcassidy2000/math/commit/89db6df1b6c161b841c6693e473ea7188581ffb8) has no unmarked odd-prime analogue. Over V=F_p^r, p odd, there are p realizable scalar seam boards whose **full scalar-label histograms agree on every named affine flat**, while the zero masks differ on a positive fraction of all pairs. This is a distinct obstruction from the [ternary scalar-versus-zero invariance gap](https://github.com/eliottcassidy2000/math/tree/7cf0ab636fd1560f596a04ae5ab8e3cee1445fcf/research/ternary_seam_zero_mask_ovoid_optimum_20261213): here even keeping all scalar counts is insufficient. The exact real linear observation rank explains the loss and when moving from lines to larger flats loses nothing further.

## Realizable collision, even with every scalar count

Fix a nonzero covector ℓ and let a_x=(ℓ(x)+b)^2ℓ for b∈F_p. The symmetric scalar label on x≠y is
[
  (a_x-a_y)(x-y)=(\ell(x)+\ell(y)+2b)(\ell(x)-\ell(y))^2.
]
Write x=m+d, y=m−d; d is taken up to sign. On an affine line whose direction is killed by ℓ, every label is zero. On any other line, for each of the (p−1)/2 nonzero step classes ±d, all p midpoint choices lie on that line, and the labels run through F_p once as m varies. Thus the scalar histogram on each individual line is independent of b. Every unordered pair of a flat lies on a unique line contained in that flat, so all individual flat histograms agree as well.

For b≠b', a non-kernel line has (p−1)/2 zero pairs for each mask, and their zero positions are disjoint (their midpoint has ℓ-value −b or −b'). There are p^(r−1) projective directions not killed by ℓ, with p^(r−1) lines per direction. The exact distance between any two of the p masks is (p−1)p^(2r−2). At 81 ternary rows, the distance is 1,458 edges despite agreement on every flat. A midpoint mark resolves the difference on every non-kernel line. No translation invariance of the full pair labels or of their zero flags is assumed: the invariance here is of the *observations*.

## Rank and exact information retained

For arbitrary real symmetric edge weights f, all flat sums factor through line sums. All line-sum rows have disjoint nonempty supports (the edges partition by their unique line), so the rank of the full flat table is
[
                        p^{r-1}(p^r-1)/(p-1).
]
This is exactly 1/binom(p,2) of the total edge dimension. For p=3, the missing information is how each line total splits over its three midpoint positions. For larger p the projective direction also groups (p−1)/2 metric step classes.

An explicit Fourier description works for readings on just one flat dimension k. Let ζ be a primitive p-th root, and for each projective direction J put
[
 g_J(m)=\sum_{d\in(J\setminus\{0\})/\pm} f(m+d,m-d).
]
At translation frequency h∈V*, a k-space L contributes only when h|L=0, and the read at that frequency is proportional to Σ_{J⊂L} ĝ_J(h). In fact sum the read of each coset t+L against ζ^{−h(t)}; this adds each midpoint m once when h kills L, giving the formula without an extra factor under the unnormalized convention on the coset quotient. Thus for each h, the matrix is point–k-space incidence in ker h (in V itself when h=0). Write n=dim ker h and P_n=(p^n−1)/(p−1). If 1≤k<n its column Gram matrix has diagonal [n−1 choose k−1]_p and off-diagonal [n−2 choose k−2]_p (zero for k=1), the first strictly larger than the second. It is invertible on the P_n columns. If k=n, there is just the all-points sum and the rank is one; if k>n there is no row. The Fourier modes together give these real ranks:
    
- 1≤k≤r−2: the full line-sum rank (all line sums reconstructible).
- k=r−1≥1: (p^r−1)/(p−1) + p^r−1.
- k=r: 1.

For example the affine-plane rank over 27 ternary rows is 39, versus 117 for all lines. At 81 ternary rows planes already give the full rank 1,080, still far below the dimension 3,240 of named edge weights. The obstruction comes from forgetting midpoint and step, not from the numerical precision of the counts. These are finite affine observations, not a global descent statement.

## Exact replay

Check all line histograms for every shift and the predicted support distance at (p,r)=(3,2),(3,3),(3,4),(5,2). The asserted distances are 18,162,1458,100. Equality for larger flats follows by decomposition into lines.

```js
function test(p,r) {
  const q=p**r, digits=x=>Array.from({length:r},(_,i)=>Math.floor(x/p**i)%p);
  const V=Array.from({length:q},(_,i)=>digits(i)), key=x=>x.reduce((s,d,i)=>s+d*p**i,0);
  const mod=x=>(x%p+p)%p, add=(x,h,t)=>x.map((a,i)=>mod(a+t*h[i]));
  let count=0;
  for(const h of V.slice(1)){
    if(h.find(Boolean)!==1)continue;
    const seen=new Set();
    for(const x of V){
      if(seen.has(key(x)))continue;
      const line=Array.from({length:p},(_,t)=>add(x,h,t));
      for(const y of line)seen.add(key(y));
      const hist=b=>{
        let z=Array(p).fill(0);
        for(let i=0;i<p;i++)for(let j=i+1;j<p;j++){
          const u=line[i][0],v=line[j][0];
          z[mod((u+v+2*b)*(u-v)**2)]++;
        }
        return z.join(",");
      };
      for(let b=1;b<p;b++)if(hist(0)!==hist(b))throw Error("line hist");
      count++;
    }
  }
  let dist=0;
  for(let i=0;i<q;i++)for(let j=i+1;j<q;j++){
    const x=V[i][0],y=V[j][0], d=(x-y)**2;
    if((mod((x+y)*d)===0)!==(mod((x+y+2)*d)===0))dist++;
  }
  if(count!==(q/p)*(q-1)/(p-1)||dist!==(p-1)*(q/p)**2)throw Error("counts");
  return [p,r,count,dist];
}
console.log([[3,2],[3,3],[3,4],[5,2]].map(([p,r])=>test(p,r)));
```
