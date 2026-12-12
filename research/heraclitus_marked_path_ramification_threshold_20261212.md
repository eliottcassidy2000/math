# The exact ramification threshold of a marked Hamilton-path point

The [5-vertex carry obstruction](https://github.com/eliottcassidy2000/math/blob/829c8c7982aa94dcf15d7f5025a51f7ee314356a/research/chan_pak_five_vertex_frobenius_lift_obstruction.md) and its [Paley(11) extension](https://github.com/eliottcassidy2000/math/blob/482d1ce86190d2e5ef5e1fed2a5b6e7541891f26/research/paley_marked_path_frobenius_carry_and_equivariance_20261212.md) give points where the same chart cannot lift Frobenius. Here we determine a different invariant exactly: **which ramified rings support an integral section through that marked special point**. For those examples every extension of ramification index at least two works, and none of index one does. Existence of a section is strictly weaker than existence of a Frobenius lift or an absolute shtuka.

## Exact criterion for multiaffine charts

Let F∈Z_p[X_1,…,X_m] be multiaffine (degree at most one per variable) and a∈Z_p^m a lift of the marked residue point. Assume v_p(F(a))=1. Let d be the least positive degree of a coefficient that is a unit in the translated polynomial F(a+Y); if none exists put d=∞. For any finite extension K/Q_p with valuation on a uniformizer equal to 1 and ramification index e=v_K(p),
```
there exists x reducing to a and satisfying F(x)=0  iff  e≥d.
```
The same criterion applies on the unit torus when all a_i are units.

**Necessity.** If e<d, on x=a+Y with every Y_i in the maximal ideal, every nonconstant term of degree <d has valuation ≥e+1, and every term of degree ≥d has valuation ≥d>e. The constant has valuation exactly e. It cannot cancel. The case d=∞ is identical.

**Sufficiency.** Keep just d variables in the support I of one unit degree-d coefficient, and leave all other coordinates at a. Substitute the uniformizer into d−1 of the selected increments, keeping only Y_j unknown. The remaining equation is A+B Y_j=0. The constant term of A has valuation e and all other terms have degree below d and valuation >e. The coefficient B has one contribution of valuation d−1 from the chosen full support, and every other contribution contains a p-divisible coefficient and has valuation ≥e>d−1. Thus Y_j=−A/B has valuation e−d+1≥1. This is an exact rational expression in the uniformizer, not a Hensel approximation. It works over **every** ramified extension individually; no residue-field or squareclass adjustment is required.

## Tournament examples

For the circulant tournament on Z/5 with arcs of increments 1 and 2, the Hamilton-path polynomial at all arc variables 1 has value 15; every single-arc derivative there is 6. There are four Hamilton paths containing both (0,1) and (1,2), so p=3 gives d=2. Fixing only these two increments to the same t gives 15+12t+4t², with roots (−3±√(−6))/2. The general criterion also yields roots on the *full* chart over every ramified K, not just this one diagonal slice. E.g. for a uniformizer ϖ, set the first increment to ϖ and the second to −(15+6ϖ)/(6+4ϖ), whose valuation is e−1.

For Paley(11), at all arc variables 1 the value is 95095=5·7·11·13·19 and each one-arc derivative is 17290=2·5·7·13·19. For p=5,13,19 the marked arcs (0,1),(1,2) occur jointly in 2569 paths, a p-unit; for p=7 the pair (0,1),(2,3) occurs jointly in 3690, a 7-unit. Hence d=2 in all four obstructed characteristics. At p=11 the first derivative is a unit, so d=1 and an unramified section exists. Arc counts here are for the specified labeled Paley orientation.

This marks the difference between adding a new path coordinate to change the chart and passing to a ramified place without changing F. It gives precise minimum ramification for the latter choice. It does not give commuting Frobenius correspondences across places or an independent bound on the height of sections in one global marked frame.

### One degree-minimal global field for the four Paley(11) sections

A single pair of arcs, (0,1),(2,5), occurs jointly in 3697 Hamilton paths, a unit at all four p=5,7,13,19. Put D=5·7·13·19=8645 and τ=√D. The field Q(τ) has discriminant D (D is squarefree and D≡1 mod 4), so it ramifies exactly at those four primes. Set all arc variables to 1 except for these two, whose increments are
```
τ,    −(95095+17290τ)/(17290+3697τ).
```
The multiaffine equation vanishes identically. Both increments at each of the four ramified places have valuation one, so this is **one global rational section satisfying all four prescribed local marks**, not four independently chosen points. Degree two is optimal: degree one cannot work at even one target place. The claim about ramification of the field should not be confused with claiming all arc values are units outside those primes; the displayed denominator already has norm −117859264705. This is a finite common-frame existence test, not an adelic height inequality.

### Exact replay
```js
function analyze(p,S){const adj=(i,j)=>S.includes((j-i+p)%p),edges=[],id=new Map();
for(let i=0;i<p;i++)for(let j=0;j<p;j++)if(adj(i,j)){id.set(i*p+j,edges.length);edges.push([i,j])}
const n=edges.length,pair=Array.from({length:n},()=>Array(n).fill(0)),sing=Array(n).fill(0);let h=0;
const dfs=(u,used,a)=>{if(a.length===p-1){h++;for(let i=0;i<a.length;i++){sing[a[i]]++;for(let j=0;j<i;j++){pair[a[i]][a[j]]++;pair[a[j]][a[i]]++}}return}for(let v=0;v<p;v++)if(!(used>>v&1)&&adj(u,v))dfs(v,used|(1<<v),[...a,id.get(u*p+v)]);};
for(let i=0;i<p;i++)dfs(i,1<<i,[]);
const modP=p===5?[3]:[5,7,13,19],ex=modP.map(q=>{for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(pair[a][b]%q)return [q,edges[a],edges[b],pair[a][b]];return [q]});
return [p,h,[...new Set(sing)],ex,p===11?pair[id.get(1)][id.get(27)]:null];
}
console.log(analyze(5,[1,2]));
console.log(analyze(11,[1,3,4,5,9]));
```
