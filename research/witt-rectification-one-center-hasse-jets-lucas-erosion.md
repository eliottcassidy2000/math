# One-center Witt chart reconstruction: exact Hasse-jet erosion

This extends the [formal two-cap rectification theorem](https://github.com/eliottcassidy2000/math/blob/f3645a3bf4c2c908e87a475435eb5e43d8178358/research/witt-rectification-identical-box-all-tail-erosion-sharp-read-count.md), and separates two uses of a Hasse read: this is a derivative of the **chart parameter**, not one of the original source's independent local probes. Compare the [original single-sector probe lemma](https://github.com/eliottcassidy2000/absolute-shtuka/blob/19dd9ce4be0b9e84f7734887e1db6d05212f4b6e/sources/heraclitus-witt-exact-probe-translation-cutoff.md).

Over characteristic p give x,y weight 1 and A,B weight p. Let F(x,y) be homogeneous of degree p with highest y exponent d>0, and translate (A,B) by λ(F(x,y),F(y,x)). Fix total weight D and the first-slot interval [L,U]. At one center λ₀, test membership in the interval through Hasse order h−1 inclusive, i.e. modulo (λ−λ₀)^h. In coordinates centered at λ₀, the exact surviving basis consists of the monomials x^a y^b A^i B^j with
```
a+b+p(i+j)=D,
L+d κ_h(i) ≤ a+pi ≤ U−d κ_h(j),
κ_h(i)=max { 0≤k<h : k≤i and binom(i,k) is nonzero mod p }.
```
Any separate bound on i+j may be imposed unchanged. In particular κ_h(i) is the largest base-p digitwise submask of i below h. This makes the plateau and jump explicit: a lone p^r-th tail power gives no nonconstant read before Hasse order p^r, then incurs the full erosion d p^r.

## Why no hidden linear combinations pass
Expand the chart parameter at its center. At order k, replacing u copies of A and v copies of B gives u+v=k; a term moves first-slot weight by at least −du and at most dv. Induct on k. A mixed term cannot leave either boundary: the pure reads at u and v already enforce those bounds whenever the two binomial coefficients are nonzero. Only the pure order-k A replacement can leak left, since pure B replacements only move right. For a fixed output tail bidegree the pure A term has exactly one source bidegree. Its lowest weight is the source's lowest weight minus dk, with nonzero coefficient, by the extreme monomial of F^k. Thus the left boundary forces the new inequality precisely when binom(i,k) is nonzero; analogously for the right boundary and binom(j,k). Conversely, the two inequalities for each monomial keep all requested orders inside the interval. This also proves the result for characteristic zero with κ_h(i)=min(i,h−1).

## Exact exchange rate for multiple marked centers
For tail degree ≤m, give center λ_s multiplicity h_s, meaning read its Hasse orders 0 through h_s−1. The forbidden coefficient polynomials have degree ≤m; membership means divisibility by the product of (λ−λ_s)^h_s. Thus **m+1 total reads suffice** for formal membership, no matter how concentrated the reads are. This works over F_p even for m≥p, without new centers or field extensions.

The universal budget is sharp. If M=Σh_s is between 1 and m, take the product P=∏(A−λ_s F)^h_s of total weight D=Mp and the interval [M(p−d)+d,Mp]. Every offending term must be pure head: any A left puts the first-slot weight within the interval. The pure head is F^M∏(λ−λ_s)^h_s; its lowest weight lies outside the interval. Thus every prescribed jet passes but the formal chart fails. At M=p with all p residue centers and h_s=1, this is exactly the finite-field alias A^p−F^(p−1)A; adding a first Hasse derivative at any one center catches it.

The connection to the [Gilbreath offset moments](https://github.com/eliottcassidy2000/math/blob/e1956704f637a89c930e83fc6eb512dca7461033/research/heraclitus-gilbreath-moment-hierarchy-width-five-six.md) is structural: each problem has a degree budget, but distinct locations and repeated reads are interchangeable only if the read retains the correct local derivatives. This computes the finite rectification model, not the simultaneous original Witt filtration or its global gluing.

## Exact replay
Independent coefficient-matrix ranks over F₂,F₃,F₅,F₇: 1,120 instances, 63,868 input columns. This replay uses F=x^p+x^(p−d)y^d.
```js
console.log((()=>{
let checks=0,cols=0,example=[];
for(const p of [2,3,5,7]) for(const d of [1,p-1])for(const D of [p,2*p,3*p,4*p,6*p])for(let h=1;h<=7;h++)for(const L of [0,Math.floor(D/3)])for(const U of [Math.floor(D/2),D]){
const M=(a)=>(a%p+p)%p;
const C=(n,k)=>{if(k<0||k>n)return 0;let z=1;for(let s=1;s<=k;s++)z=z*(n-s+1)/s;return M(z)};
const f=(i)=>{for(let k=Math.min(i,h-1);k>=0;k--)if(C(i,k))return k};
const inv=(x)=>{for(let k=1;k<p;k++)if(M(x*k)===1)return k};
const piv=new Map, J=D+1, P=8;
let want=0,n=0;
for(let i=0;i*p<=D;i++)for(let j=0;(i+j)*p<=D;j++)for(let a=0;a+(i+j)*p<=D;a++){
const r=a+i*p;if(r<L||r>U)continue; n++;
if(r>=L+d*f(i)&&r<=U-d*f(j))want++;
const v=new Map; const add=(k,c)=>{let z=M((v.get(k)||0)+c);if(z)v.set(k,z);else v.delete(k)};
for(let u=0;u<=i&&u<h;u++)for(let w=0;w<=j&&u+w<h;w++)
for(let g=0;g<=u;g++)for(let v0=0;v0<=w;v0++){
const R=r-d*g+d*v0;if(R>=L&&R<=U)continue;
add((((u+w)*P+(i-u))*P+j-w)*J+R,C(i,u)*C(j,w)*C(u,g)*C(w,v0));}
while(v.size){let k=Math.min(...v.keys()), c=v.get(k); if(!piv.has(k)){piv.set(k,new Map([...v].map(([z,t])=>[z,M(t*inv(c))])));break}for(let [z,t] of piv.get(k))add(z,-c*t);}
}
if(n-piv.size!==want)throw Error(JSON.stringify({p,d,D,h,L,U,n,rank:piv.size,want}));
cols+=n;checks++;
}
return {checks,cols};
})())
```
