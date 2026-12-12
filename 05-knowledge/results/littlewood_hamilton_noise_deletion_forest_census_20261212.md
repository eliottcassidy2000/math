# Vertex deletion separates Hamilton-Walsh arrangements that full-board means conflate

[Kaczynski's exact Walsh formula](https://github.com/eliottcassidy2000/math/commit/303f028595ff2aa44b4f64b585e5b8e8acab59e6) reads signed even paths on the tournament cube. Add a second control, induced-board size. This gives an exact inversion that separates the *number of path components*, not just total marked degree. The first extra distinction is at six vertices: two boards agree on the full backwards-arc histogram (hence on every mean obtained by fair apex attachment) but disagree after one deletion.

## Two controls and the invariant they recover

For a tournament T with n labeled vertices, let R_(e,b)(T) be the signed sum over all linear forests with e edges and b nontrivial components, each component of positive even length. A path's sign is the product of the tournament signs along one traversal (forward arc +1, backward −1). Reversing that traversal leaves the product unchanged. A forest with e edges and b nontrivial components occupies e+b marked vertices. Isolated vertices outside this support need not be listed.

Choose a uniformly random induced m-vertex subtournament, then independently flip its arcs with probability (1−rho)/2. Let B_m(rho) be its expected Hamilton count divided by the uniform mean m!/2^(m−1). For e>0 its rho^e coefficient is
```
[rho^e] B_m =
  sum_b 2^b R_(e,b)(T) * (m-e)_(falling b) / (n)_(falling e+b).
```
Use zero terms when m<e+b; the constant coefficient is one. The normalized Walsh coefficient of a particular present forest, before sampling, is its sign times 2^b (m−e)!/m!. To appear, its e+b marked vertices must all survive, with probability (m)_(falling e+b)/(n)_(falling e+b). Multiplying gives the formula.

Consequently for each positive even e, read sizes m=e+1,...,e+min(e/2,n−e) (or just below those as zero tests). At row m=e+j, every term with b>j vanishes, and the b=j diagonal coefficient is nonzero. This is triangular recovery of all R_(e,b). At a single size m=n only one mixture of component counts is visible for each e. For one deletion from size n, the per-forest coefficient multiplier is exactly (n−e−b)/(n−e); this is the deletion filter for the component count.

This observer recovers *signed totals* in each (e,b) cell. It does not locate the forests individually or distinguish their separate even lengths if those have the same total and component count.

## Why the full-board path-cover vector cannot already do this

Let F_T(x)=sum over vertex orders of x^(backward arc count). For a fixed order, its consecutive factors are (1+x)/2+(1−x)/2 times its orientation sign (the sum of those two terms, with the sign multiplying only the latter). Reverse even path blocks exactly as in the Walsh calculation. It follows that
```
F_T(x) = n! ((1+x)/2)^(n−1) B_n((1−x)/(1+x)).
```
Thus the entire backwards-arc histogram, the full ordered path-cover vector, and the full-board noisy mean polynomial all encode the same weighted sum per degree, before deletion. The [marked apex recursion](./littlewood_marked_apex_path_cover_transfer_and_first_collision_20261212.md) shows in particular why these boards have the same future Hamilton means under fair attachments. But the deletion operator multiplies the individual b layers differently.

The first room for multiple b at fixed e is e=4, with b=1 (one path of length four, five vertices) or b=2 (two paths of length two, six vertices). Hence below six vertices full-board observations determine the entire stated deletion family. At n=6, masks 61 and 83, with bits read on lexicographically ordered unordered pairs and 1 denoting smaller to larger, have identical full histogram
```
17, 105, 238, 238, 105, 17.
```
The sums of Hamilton counts on the six one-deletion cards are respectively 38 and 34. In other words their full recursion agrees for fair additions, yet their first recursive deletion differs; this is not just an isomorphism distinction.

## Replay

```js
function scan(n){
 const edges=Array.from({length:n},()=>[]);let c=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges[i][j]=edges[j][i]=c++;
 const no=[],short=[];
 function walk(P,R,M){
  if(P.length===n-1)short.push([R,M]);
  if(P.length===n){no.push([R,M]);return;}
  const v=P.at(-1);
  for(let u=0;u<n;u++)if(!P.includes(u)){
   const e=v===undefined?0:1<<edges[v][u];
   walk([...P,u],R|(v<u?e:0),M|e);
  }
 }
 walk([],0,0);
 const pc=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
 const seen=new Map;
 for(let x=0;x<1<<c;x++){
  const d=Array(n).fill(0);for(const [r,m] of no)d[pc((x^r)&m)]++;
  let S=0;for(const [r,m] of short)S+=!((r^x)&m);
  const key=d.join(),y=seen.get(key);
  if(y&&y.S!==S)return {d,A:y,B:{x,S}};
  seen.set(key,{x,S});
 }
}
console.log(scan(6));
```
