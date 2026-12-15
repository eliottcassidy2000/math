# Angular incidence versus taking fixed digits of a Fourier lattice

The [rank-two three-band theorem](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md) concerns the Fourier sector whose functions are fixed by **wild** unit dilation as well as carrying a **tame** character. The [weighted Newton note](https://github.com/eliottcassidy2000/math/blob/c9f993b8f455947eb9e93b2d1c8d74897479fc0b/research/scalar-angular-incidence-full-weighted-digit-smith.md) retracts its proposed full angular formula. The Newton basis does give a correct tame Fourier formula, but taking wild fixed points *after* passing to the residue filtration is a strictly weaker construction. The resulting discrepancy can be priced at every conductor of a cyclic group.

Let B be a finite abelian p-group of exponent p^a, p odd, O=Z_p[ζ_(p^a)], π=ζ_(p^a)−1. In the value lattice V=O^B let L be the full Fourier image. For D≥0 put F_D=(π^(−D)L∩V) mod π, a subspace of F_p^B. Write U for wild units and use tame weight j with 1≤j≤p−2, in the convention f(ux)=ω(u)^j f(x). The true angular Fourier lattice is L∩V^(U,j), not a choice of fixed elements in F_D. In fact Fourier intertwines value dilation with inverse dilation on source coefficients, and Fourier is injective, so a value in the intersection has a uniquely prescribed fixed, weighted coefficient vector. Reduction of V^U is all wild-invariant residue functions because U simply permutes positions.

## What the tame Newton computation really gives

In a cyclic coordinate of depth b, the Newton polynomials ∏_(i<m)(T−ζ_(p^b)^i) give an integral triangular change on the source. Their evaluations divided by the value on the diagonal node m form a unit triangular value basis. Indeed any interval of length m has at least floor(m/p^s) multiples of p^s; equality at every s holds on [1,m]. The valuation on the diagonal in π-units is p^(a−b) w_b(m), with
```
w_b(m) = sum_(1≤h≤m) p^v_p(h)
       = sum_l c_l m_l,
c_0=1,  c_l=(l+1)p^l−l p^(l−1) for l≥1,
```
where m_l are the base-p digits. The normalized evaluation reduces to binom(x,m) mod p: if the interval has an excess of multiples at some level both expressions vanish; otherwise the unit root-of-unity contributions at each valuation cancel in the ratio, leaving the p-free binomial ratio. Lucas gives the product of digit binomials. Tensoring the bases shows F_D is precisely the span of reduced digit monomials of weighted degree ≤D, with weight p^(a−b)c_l on digit l of a depth-b coordinate. Tame dilation is triangular in descending digit priority: the leading term scales by u^(sum of exponents), while a carry depends only on lower digits. The filtration is stable since the Fourier map intertwines dilation. Thus in the tame j part, the associated multiplicity at D is the count of digit monomials of exact weight D with digit sum j mod p−1. This computes the tame Fourier block over O, with no wild restriction.

For any B of exponent p^a, the earliest nonzero naive wild fixed digit of tame weight j occurs at D=j. A degree-j monomial in the lowest digit of a maximal-depth coordinate gives one, since wild units fix that digit. Nothing occurs below j by the tame count. The actual angular Fourier lattice first appears at D=p^(a−1)j: the [orbit sum](https://github.com/eliottcassidy2000/math/blob/dd98cf0ad2bb06906b24af917296d8fba9b726dc/research/scalar-angular-incidence-reciprocal-smith-duality.md) factors off a Gauss scalar of that valuation and the order-p angular rows give at least one unit entry. Hence the gap is already strict for every a>1, not just for an isolated rank-two counterexample.

## Exact cyclic comparison

For B=Z/p^a, a tame-weight-j wild-fixed function is determined by one scalar on each valuation stratum k=0,…,a−1. In the residue digit algebra a basis is
```
f_k = x_k^j product_(l<k)(1−x_l^(p−1)).
```
Indeed wild units act transitively on the points in a stratum with a given first nonzero digit, and tame units relate those p−1 possibilities. Each f_k has a distinct highest-weight monomial involving x_k, absent from all other f_i. The naive appearance depths, in ascending order, are therefore
```
d_k = j c_k + (p−1) k p^(k−1)
```
with the second term zero at k=0; the sum of the first k c_l telescopes to k p^(k−1). In contrast, the true angular Fourier appearance depths are
```
D_k = p^(a−1)[j+(p−1)k].
```
For a value representative x=p^k only the orbit of characters of order p^(k+1) survives the wild average with nontrivial tame weight: lower orders give trivial evaluation; higher orders sum to zero within each wild fiber. Its value is p^k times the tame Gauss sum. This gives a diagonal comparison after the order marks are matched. For k≥1 the difference D_k−d_k is at least (p−1)k p^(k−1)(p−1−j)>0; at k=0 it is positive for a>1. For p=3,a=2,j=1 the naive pair is (1,7), the true pair (3,9), both in π-units. Accordingly the tame filtration and its wild fixed-digit subspaces do not compute angular Smith factors by reduction alone.

## Archive links and scope

The [first-digit Smith atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/b09a7b6a614eec63cf4bc581e8439a1ac2455f66) suggests separating the reduced image from its lifts; [Newton wheel digit contraction](https://github.com/eliottcassidy2000/math/commit/e0125cfe8894c61478adece45850652a40a34810) suggests testing complete digit fibers with Lucas; [wild norm socles](https://github.com/eliottcassidy2000/math/commit/44f410a7d92a30ff78f743abb86473e4e79d2383) give a separate example where a tame mark does not specify the wild action. Here the strict test concerns a scalar Fourier orbit lattice, not a Lean projective lift or an absolute shtuka.

## Finite replay of the naive depths

This computes the dimension of the simultaneous tame and wild conditions directly on each truncated Newton space. It does not assume the stratum basis.

```js

function run(p,a,j){
 const N=p**a, w=Array.from({length:a},(_,l)=> (l+1)*p**l-(l?l*p**(l-1):0));
 const digits=x=>Array.from({length:a},(_,l)=>Math.floor(x/p**l)%p);
 const V=Array.from({length:N},(_,x)=>digits(x));
 const bin=(x,k)=>{let b=1;for(let s=1;s<=k;s++)b=b*(x-s+1)/s;return b;};
 const cols=V.map(k=>[k.reduce((r,d,l)=>r+d*w[l],0),V.map(x=>x.reduce((z,d,l)=>z*bin(d,k[l])%p,1))]);
 const mod=x=>(x%p+p)%p, pow=(x,n)=>Array.from({length:n}).reduce(z=>z*x%p,1);
 const rank=rows=>{rows=rows.map(v=>v.slice());let r=0;for(let i=0;i<(rows[0]?.length??0)&&r<rows.length;i++){
  const t=rows.findIndex((row,k)=>k>=r&&row[i]);if(t<0)continue;
  [rows[t],rows[r]]=[rows[r],rows[t]];const u=pow(rows[r][i],p-2);
  for(let k=r+1;k<rows.length;k++){const m=rows[k][i]*u%p;if(m)for(let z=i;z<rows[k].length;z++)rows[k][z]=mod(rows[k][z]-m*rows[r][z]);}
  r++;
 }return r;};
 let t=2;while(Array.from({length:p-2},(_,k)=>k+1).some(k=>pow(t,k)===1))t++;
 const v=Number(BigInt(t)**BigInt(p**(a-1)) % BigInt(N));
 const C=cols.map(([d,c])=>[d,[...c.map((x,i)=>mod(c[(i*(1+p))%N]-x)),...c.map((x,i)=>mod(c[i*v%N]-pow(t,j)*x))]]);
 const depths=Array.from({length:a},(_,k)=>j*w[k]+(p-1)*w.slice(0,k).reduce((s,x)=>s+x,0));
 for(const h of [...new Set(cols.map(c=>c[0]))]){
  const L=C.filter(c=>c[0]<=h).map(c=>c[1]);
  if(L.length-rank(L)!==depths.filter(x=>x<=h).length)throw Error([p,a,j,h]);
 }
}
for(const [p,a] of [[3,1],[3,2],[3,3],[5,1],[5,2],[7,2]])for(let j=1;j<p-1;j++)run(p,a,j);

```
