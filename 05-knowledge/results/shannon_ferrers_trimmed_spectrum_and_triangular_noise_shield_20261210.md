# Exact trimmed Ferrers spectrum and a triangular noise shield

Let Q be fixed, π=1−1/Q and v=1−π². The [star correction](shannon_ferrers_exact_star_correction_and_four_corner_influence_20261210.md) yields a particularly simple **exact** spectrum. In the normalization with total mass V_n:

* Each singleton edge has weight (Q−1)Q^-n.
* A complete upper rectangle with at least two rows and two columns, or such a rectangle with precisely its diagonal corner missing at a common pivot, has weight Q^-n(Q−1)^(number of rows + number of columns−1).
* No other supports occur. In particular every non-singleton single-row star vanishes exactly.

This cancellation makes it possible to protect only the boundary scales that the long matching misses. For any fixed α>1 there is a deterministic refresh design with correlation at most n^-α using only

    (1/2)(α−1)² (log_Q n)² + O_(Q,α)(log n log log n)

entries. Use a triangular corner shield and then a disjoint long matching. This improves the leading budget coefficient of the complete corner block. It is a construction, not a claim that this coefficient is optimal.

## Trim the exact spectrum

In the nonempty-tail rectangle mixture, a star on row i with T its nonempty column set can arise from pivot i, with probability mass after multiplying by n equal to Q^-n(Q−1)^(|T|+1). The only other possible pivot is min T, now a forced column, which contributes Q^-n(Q−1)^|T| if |T|≥2; otherwise that pivot has empty tail and is disallowed. Subtract the star correction Q^-n(Q−1)^|T|(Q−2+2·1_(|T|≥2)). The result is zero for |T|≥2 and (Q−1)Q^-n for |T|=1.

Every rectangle on multiple rows has a unique pivot, the smallest column. Indeed if the pivot row is selected, the forced column misses exactly its diagonal corner; if it is not selected, the rectangle is complete. The forced column is present because at least one selected row lies strictly before the pivot. Thus the row and tail-column Bernoulli probabilities give exactly the stated mass. The result also excludes one-column multirow supports. As a check, for Q=2 all positive spectral-support masses in this normalization are the same Q^-n; the replay below verifies that equality by direct Walsh transform through size six.

## Shield the growing boundary, match across the interior

Take h,s with 2(h+s)≤n. Refresh the staircase of h(h+1)/2 entries

    (r,n+1−c),        r,c≥1, r+c≤h+1.

Also refresh a matching from rows h+1,…,h+s to columns n−h−s+1,…,n−h; its endpoint sets are disjoint from the staircase. By the exact spectrum result, the remaining unnormalized Fourier mass is bounded by the avoided nonempty-tail rectangle mass, plus exponentially small singleton mass. Let x=Q^-h.

At a pivot i≤h, a multirow support must select at least one row in the first i. If its earliest selected row is r, the associated probability is πQ^-(r−1), and all its h−r+1 erased tail columns must be absent, costing Q^-(h−r+1). Summing over r gives at most hπ x at each such pivot. At a pivot in the last h columns, the nonempty tail must have a largest kept column n+1−c. Its probability is πQ^-(c−1), and avoiding its refreshes forces all h−c+1 associated early rows to be absent. This gives the same bound. Thus all these boundary pivots cost O_Q(h²x) in scaled spectral mass. The argument uses the multirow restriction: an empty row set in a left-boundary pivot cannot be counted as surviving nonempty spectrum.

Between the staircase ends, its entire block sees the pivot, and the probability of avoidance there is at most (1+hπ)x: either all h early rows are absent, or use the same first-row argument. The matching uses disjoint row and column marks, so multiply this by v^s in the middle interval, where all matching edges cross as ordinary edges. In the left matching corridor the number of crossing edges increases from 1 to s; in the right corridor the number excluding the forced-column edge decreases from s−1 to 0. Drop the forced-column edge test to upper bound avoidance; the resulting factors have bounded geometric sum on both corridors. With V_n asymptotic to n, the normalized residual correlation is consequently

    O_Q( h Q^-h v^s + (h+1)² Q^-h/n + n Q^-n ).

The refreshed entries are fixed before observing the upper tile. Set h=ceil((α−1)log_Q n + 3 log_Q log n) and s=ceil(log n/|log v|). Both terms are o(n^-α), and the budget is h(h+1)/2+s as asserted. The central matching handles generic cuts, while the staircase clears the now explicit two-row boundary supports. Compare the [complete corner block](https://app.slack.com/archives/C0CR5PHT4LR/p1796943291106519) and [qualitative matching/complete-block combination](https://app.slack.com/archives/C0CR5PHT4LR/p1796943297707419).

## Exact binary replay

```js
for(let n=2;n<=6;n++){
 let e=[];for(let r=1;r<=n;r++)for(let c=r+1;c<=n;c++)e.push([r,c]);const N=2**e.length,S=new Float64Array(N);
 for(let u=0;u<N;u++){
  let rows=new Uint32Array(n);e.forEach(([r,c],b)=>rows[r-1]|=((u>>b)&1)<<(c-1));let z=1<<n;
  for(let x=1;x<1<<n;x++){
   let j=31-Math.clz32(x&-x),ok=true;
   for(let i=0;i<=j;i++){let a=rows[i]&x,v=0;while(a){v^=1;a&=a-1;}if((v^(x>>i&1))!==0){ok=false;break;}}
   if(ok)z+=1<<(j+1);
  }S[u]=z;
 }
 for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)for(let j=i;j<i+h;j++){let a=S[j],b=S[j+h];S[j]=a+b;S[j+h]=a-b;}
 for(let m=1;m<N;m++){
  let R=new Set(),T=new Set(),z=0;for(let j=0;j<e.length;j++)if(m>>j&1){R.add(e[j][0]);T.add(e[j][1]);z++;}
  let r=Math.max(...R),t=Math.min(...T);
  let target=z===1 || (R.size>=2&&T.size>=2&&r<=t&&z===R.size*T.size-(r===t?1:0))?1:0;
  if((S[m]/N)**2!==target)throw Error([n,m,target,S[m]/N]);
 }
}
```
