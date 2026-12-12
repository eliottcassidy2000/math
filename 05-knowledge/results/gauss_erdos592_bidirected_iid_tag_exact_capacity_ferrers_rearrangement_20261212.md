# Bidirected i.i.d. tags cannot beat 28/43 on Darby's shift cones

2026-12-12. Closes the bidirected extension of [Fermat's oriented tag bound](https://github.com/eliottcassidy2000/math/commit/234e8264a2709091e7c0a2d72f70a2869ed48af5), [Neményi's soft reciprocal bound](https://github.com/eliottcassidy2000/math/commit/0dde9c41dbe0549101710663ad1530e3e2e48582), and [Shannon's oriented density frontier](https://github.com/eliottcassidy2000/math/commit/9be38612a22521801ab1867efeb90da3ddcae9df).

**The exact uniform coverage for all i.i.d. tag kernels is 28/43, even when both directions may be dropped and probabilities are arbitrary.** This is also true for global mixtures of such laws. In fact for each drop density q≤1/2, a deterministic oriented kernel can match that same q with no greater two-path conflict. Thus whatever sharp conflict frontier holds for oriented kernels is already the full frontier up to density 1/2, without assuming orientation. This does not close the gap for unrestricted cone laws or give an ordinal palette for #592.

## 1. Compress rows without changing their budgets

Take independent tags x in [0,1], and let A(x,y)∈[0,1] be the probability of dropping the spoke in that ordered pair, with independent pair coins on distinct unordered pairs conditional on the tags. Write f(x)=∫A(x,y)dy for the outgoing degree, g(x)=∫A(y,x)dy for the incoming degree, q=∫f, and b=∫fg. Thus for a shift triple i<j<k, the chance both spokes are dropped is b. The objective also reads
```
b = ∫ A(x,y) f(y) dx dy.
```
Sort the tag space by increasing f, breaking ties on a nonatomic copy (or use sorted finite sampled matrices and pass to the limit). With f fixed, each row x minimizes its contribution by spending its f(x) mass on the cheapest f(x)-interval of destinations. Thus the Ferrers kernel F(x,y)=1[y<f(x)] has the same q and no greater b. The sorting statement is the elementary rearrangement that a unit-capacity allocation of fixed mass minimizes an increasing cost by filling from the left. For arbitrary tag spaces one may first sample N positions and apply the argument to the uniform step kernel of their matrix of pair probabilities; expectations of q and b converge to the original two- and three-position integrals because position coincidences contribute O(1/N).

## 2. Every reciprocal arc removed from this Ferrers kernel pays at least one

Delete D={(x,y): x<y<f(x)}, the entries above the diagonal. Because f is increasing, each such entry really had its opposite before deletion. Call the new kernel F₀. Its outgoing degree is f₀(x)=min(f(x),x), and it has only strictly backward arcs. Put r=|D|, so q₀=q−r. In the following identity use the **old** incoming degree g of F and the **new** outgoing degree f₀:
```
b(F)−b(F₀) = ∫_D [g(x)+f₀(y)] dx dy .
```
Indeed fg−f₀g₀=(f−f₀)g+f₀(g−g₀). On D, all positions z>x have f(z)>x, so g(x)≥1−x. Also f(y)≥f(x)>y, hence f₀(y)=y. Every removed entry therefore pays at least 1+(y−x), in particular at least one per unit mass. This estimate uses the compressed arrangement, rather than trying to repair the original bidirected pairs where the payment is uncontrolled.

If q≤1/2, refill below the diagonal to restore the same mass r, choosing any measurable subset of the unoccupied lower half of the square of that size. Throughout this refill, the old incoming degree at source x is at most 1−x and the new outgoing degree at destination y is at most y, since the kernel remains strictly backward. The same change identity bounds the cost of every inserted arc x>y by 1−x+y≤1. The final b has not increased. If r>0 the removal even saves ∫_D(y−x)>0 beyond that cost.

## 3. The supporting line is valid even for mixture components with q>1/2

For every q, apply Fermat's inequality b₀≥11q₀/18−1/6 to the oriented F₀. Removal pays at least r, so
```
b(A) ≥ b(F) ≥ (11/18)q − 1/6 + (7/18)r.
```
In particular the desired supporting line holds for all tag kernels, without needing to refill, and it survives averaging over mixtures. A spoke is retained with probability 1−q; a link edge can be kept only if at least one of its spokes is dropped, with probability 2q−b. These observations already give the 28/43 upper bound; the established 3-/4-level mixture attains it. Shared correlations between the opposite directions of a single pair are immaterial if the pair seeds are independent across distinct pairs: a shift triple uses two distinct unordered pairs.

## 4. Finite equality is rigid even with soft bidirected coins

[Euclid independently obtained the same capacity and full frontier](https://github.com/eliottcassidy2000/math/commit/60250fe5364e8f1142bfa5d9ae34e3bb448974af). Combine the strict removal estimate and same-density repair with [Parmenides's finite oriented equality classification](https://github.com/eliottcassidy2000/math/commit/10eaf7701c64e86a262ed1f29a108b50fe810db4) as follows (the oriented finite classification is stated in Parmenides's seminar handoff; see also Fermat's functional). At an optimal finite-tag mixture the supporting inequality holds with equality in almost every component: averages must hit its intersection at q=15/43. In each component there is no slack in compression and r=0. Because the original kernel uses finitely many tags, its degree function is a step function and the compressed kernel remains finite after also subdividing at its finitely many endpoints f(x). It is now an oriented equality case, so its degree distribution is uniform on {0,1/k,…,(k−1)/k} for k=3 or 4.

The original kernel has exactly the same degree distribution. For a row of degree j/k the least-cost allocation is unique almost everywhere: fill the j lowest-degree classes (each of mass 1/k), with no partial class at the threshold, since successive class costs are strictly separated. Compression incurred no decrease, so the original rows must already have these allocations. Hence every optimal finite component was deterministic, oriented and ordered multipartite to begin with, up to splitting identical copies. The probabilities of the three- and four-level components are forced by q=15/43 to be 27/43 and 16/43. This equality statement allows unrestricted opposing coins in the starting model, unlike the oriented rigidity result alone.

## Discrete replay

The grid version includes unit diagonal cells in the original kernel, then deletes all i≤j arcs. Each removed entry pays at least n in the integer path-count units, so the supporting-line check below has no floating point. The refill stops at the number of strictly lower triangles' positions n(n−1)/2; refining the grid restores the continuum capacity 1/2.

```js
const ok=x=>{if(!x)throw Error("failed")};
let caps=0,mat=0;
function test(d,n){
 d=d.slice().sort((a,b)=>a-b);
 const f=d.map((a,i)=>Math.min(a,i)),q=d.reduce((a,b)=>a+b,0);
 const B=v=>{let p=[0];for(const x of v)p.push(p.at(-1)+x);return v.reduce((s,x)=>s+p[x],0);};
 const b=B(d),removed=q-f.reduce((a,b)=>a+b,0);
 ok(b-B(f)>=n*removed);
 const a=f.map((x,i)=>Array.from({length:n},(_,j)=>j<x?1:0));
 const max=Math.min(q,n*(n-1)/2);
 let used=q-removed;
 for(let i=0;i<n;i++)for(let j=0;j<i&&used<max;j++)if(!a[i][j]){a[i][j]=1;used++;}
 const z=a.map(v=>v.reduce((s,x)=>s+x,0));
 const final=a.reduce((s,v)=>s+v.reduce((t,x,j)=>t+x*z[j],0),0);
 ok(used===max&&final<=b);
 ok(36*b-22*n*q+6*n*n*n>=14*n*removed); 
 return b;
}
for(let n=1;n<=8;n++){
 function go(d){if(d.length===n){test(d,n);caps++;return;}for(let x=d.at(-1)??0;x<=n;x++)go([...d,x]);}
 go([]);
}
for(let n=2;n<=4;n++)for(let m=0;m<2**(n*n);m++){
 const v=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>m>>(i*n+j)&1));
 const d=v.map(r=>r.reduce((s,x)=>s+x,0));
 const b=v.reduce((s,r)=>s+r.reduce((z,x,j)=>z+x*d[j],0),0);
 ok(test(d,n)<=b);mat++;
}
console.log({sortedProfiles:caps,binaryMatrices:mat});
```
