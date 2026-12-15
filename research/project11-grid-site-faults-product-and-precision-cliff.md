# Local site faults on a grid: product law and a precision cliff

The [one-axis weighted fault tree](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7467979d9a5dbc442633bd85944ba920e5384862/sources/padic-value-packet-weighted-fault-tree.md) finds the weighted distance for primitive polynomial differences. The following two extensions keep the physical sites intact. They concern raw values at distinct points in a supplied additive chart, not Hasse jets or a construction of the common Lean chart.

## One arbitrary axis, other axes unramified: exact product

On S×T₁×⋯×T_r, let the input degrees along the axes be bounded by d₀−1,d₁−1,…,d_r−1. Assume within each T_i all pairwise differences are units and d_i≤|T_i|. Give each site product weight w₀(x)Πw_i(y_i), with positive weights. Rows over x may even be read at an x-dependent precision H_x, as long as the whole row has that same precision.

Let Δ_S be the smallest w₀-weight of positions at which a primitive polynomial of degree <d₀ is visible (not zero modulo π^H_x). Let η_i be the sum of the smallest |T_i|−d_i+1 weights on T_i. Then the exact site distance is Δ_S Πη_i.

Proof: Expand in the other variables and choose one coefficient polynomial on S that is primitive. On every row where that coefficient is visible, the row polynomial is nonzero modulo π^H_x. Divide by the lowest valuation of *any* coefficient on that row and reduce. A nonzero field polynomial remains, so its weighted support is at least Πη_i by the ordinary grid induction: the top coefficient in one variable survives on a set of the prior distance, and a surviving univariate polynomial misses at most its degree many sites. This proves the lower bound. Attain it with a product of a one-axis extremizer and simple linear factors vanishing at the d_i−1 heaviest sites on each unit axis. Its nonzero values on the unit axes are units, so no precision is lost beyond the first axis.

There is a related arbitrary-weight bound when the site weights do not factor. Compute the field minimum on each row separately (for one unit axis, the sum of |T|−d₁+1 smallest weights). Use these row minima as the weights in the S-axis optimization. This lower bound is sharp whenever one choice of the y-root sites simultaneously minimizes each contributing row. No such alignment is assumed by the general bound.

## Every axis in one equidistant clump: sharp simultaneous threshold

Let the read sites be a full product of coordinates x_ij=c_i+π^a_i y_ij, where the y_ij on each axis are pairwise distinct modulo π. Use a finite downset U of allowed monomials with every exponent α_i<|T_i|, common precision H, and unit site weights. Put A=max_(α∈U) Σ_i a_i α_i. Then the distance is exactly

    zero                         if H≤A;
    min_(α∈U) Π_i (|T_i|−α_i)   if H>A.

Translate to the c_i; this triangular coefficient change is integral unimodular on U. Rescaling into the distinct y coordinates multiplies each monomial by π^(Σ a_i α_i), hence a primitive polynomial has some coefficient of valuation ≤A. When H>A divide by the minimum resulting coefficient valuation and reduce. At least the field downset distance survives. The latter follows by induction on axes using a lexicographic leading monomial; for one axis the standard root bound applies. That distance is attained using a product of linear factors at α_i sites on each axis, for an α attaining the minimum. The product is monic at α and all other exponents lie below α, so it is a primitive allowed polynomial. Its nonzero grid values have valuation exactly Σ a_i α_i. When H≤A, choose an α of weight A and the translated monomial gives zero on the whole grid despite being primitive.

This case has no gradual increase in distance at all: every added digit below the threshold can preserve ambiguity, and the next one buys the full field fault distance. For example on {0,p}² with bilinear input, each separate axis recovers primitive differences at precision two, but the mixed term xy still vanishes mod p² everywhere. Precision three gives distance one. This is a physical product-site version of the [Ferrers collision spectrum](https://github.com/eliottcassidy2000/math/blob/7064f10646f5b06382ca9c4ff750d525a5a5d916/research/project11-boolean-ferrers-many-collision-smith.md): one integral mixed direction can survive each projected test separately.

## Exact replay
```js
let checks=0;const test=(S,T,m,dx,dy)=>{
 const q=2**m,d=dx*dy,n=S.length*T.length, vals=[];
 for(const x of S)for(const y of T){const a=[];for(let j=0;j<dy;j++)for(let i=0;i<dx;i++)a.push(x**i*y**j);vals.push(a);}
 let best=n,nvec=q**d;for(let t=0;t<nvec;t++){let a=[],u=t;for(let i=0;i<d;i++){a.push(u%q);u=Math.floor(u/q);}if(!a.some(v=>v%2))continue;let v=vals.filter(row=>row.reduce((s,b,i)=>s+b*a[i],0)%q).length;best=Math.min(best,v);}return best;};
for(let m=1;m<=3;m++){let a=test([0,2,1],[0,1],m,2,2),u=test([0,2,1],[0],m,2,1);if(a!==u)throw Error('product');checks++;
let b=test([0,2],[0,2],m,2,2);if(b!==(m>=3?1:0))throw Error('collapse');checks++;}
console.log(checks);
```
