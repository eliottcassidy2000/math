# Blind unit-weight wheels over a cyclic prime power

For m group contributions in Z/p^h, require the unit-weight sum on **every** survivor set of size ≥s to be exactly uniform on an equally weighted board list. Write r=m−s+1 and d=ceil(r/(p−1)). Assume at least r groups can take every value. Then **p^(h+d−1) divides the number of boards**. This bound is exact for r<p², for every h; it is also exact for h=1 at all r. It differs from [the elementary-abelian exponent max(h,d)](https://github.com/eliottcassidy2000/math/blob/e15b34fdc7e4e926edbb66e8e51f2bd45f9f3ea0/research/fermat-prouhet-blind-erasure-unit-weight-finite-field-exact-budget.md). For instance three effective groups need **16 boards mod 4**, versus 8 for the additive field F₄. Five effective groups need **81 boards mod 9**, versus 27 for F₉ (here d=3). These are synthetic list sizes, not estimates on primes.

## Lower bound: keep the cyclic group ring, not one character at a time

Let Q=p^h, J(z)=1+z+...+z^(Q−1), T=1−z, and R=Z_p[z]/(J). In R we have z^Q=1. For boards x form the multiaffine polynomial F(t)=sum_x product_i (1−t_i z^(x_i)). Exact uniformity makes every coefficient indexed by a survivor set of size ≥s vanish in R, so F has degree at most s−1. On the two-point grid t_i in {1,z}, every factor of every term is in (T), so F takes values in (T^m).

Write F(1+y)=sum_I a_I y^I. The grid y_i∈{0,−T} and finite differences show T^|I| a_I∈(T^m). Multiplication by T is injective on R (the module is free over Z_p and J(1)=Q is nonzero). Therefore a_I∈(T^(m−|I|)). At y_i=−1 this gives N=F(0)∈(T^r).

Here the integer intersection is explicit. In Z_p[T]/(T^r), the only possible multiplier of J(1−T) representing N is the truncation of N/J(1−T), computed over Q_p. Write U(T)=J(1−T)/Q. Its coefficient u_j is (−1)^j binom(Q−1,j)/(j+1) for j<Q. Each binomial numerator is a p-unit: (1+X)^(Q−1) modulo p is the truncated alternating geometric series. Thus v_p(u_j)=−v_p(j+1)≥−j/(p−1). For j>0 equality holds only at j=p−1. Expand 1/U as a geometric series in 1−U. Its coefficient at j has valuation at least −floor(j/(p−1)); at j=(d−1)(p−1)<r, the unique lowest-valuation composition consists entirely of parts p−1, so equality holds (j=0 is immediate). Therefore the coefficients of N/J up to degree r−1 are all integral if and only if v_p(N)≥h+d−1, proving the claim. This uses the cyclic augmentation-ideal filtration, keeping the gluing of the cyclotomic factors that separate characters would discard.

## Construction and its range

Pin s−1 coordinates (including all immobile groups), and put the other r groups into d bins of sizes ≤p−1. Let U be uniform mod p^h. For bin index i=1,...,d take an independent correction B_i uniform in {0,...,p^(a_i)−1}, where a_i counts the levels v=1,...,h for which i>(p^v−1)/(p−1). Each group in bin i reads U+B_i. If a survivor set retains n>0 active groups with bin counts c_i, its sum is nU+sum_i c_i B_i. Let v=min(v_p(n),h). When v=0, U suffices. Otherwise n≥p^v, and the first (p^v−1)/(p−1) bins hold at most p^v−1 groups, so some later bin has c_i∈{1,...,p−1} and a_i≥v. Its correction is uniform mod p^v, while nU uniformly fills the subgroup p^v Z/p^h, giving exact uniformity overall. The upper bound uses

    p^[h + sum_(v=1)^h max(0, d − (p^v−1)/(p−1))]

boards. If r<p² then d≤p+1 and only v=1 contributes; if h=1 only that level is present anyway. General larger r may have a gap; no optimality there is asserted.

## Exact replay

```js
function run(p,h,r){
 const q=p**h, d=Math.ceil(r/(p-1)), lengths=Array.from({length:d},(_,i)=>Math.min(p-1,r-i*(p-1)));
 const powers=lengths.map((_,i)=>p**Array.from({length:h},(_,j)=>j+1).filter(v=>i>=Math.floor((p**v-1)/(p-1))).length);
 const N=q*powers.reduce((a,b)=>a*b,1); let checked=0;
 function choose(L,j){
  if(j<d){for(let c=0;c<=lengths[j];c++)choose([...L,c],j+1);return;}
  const n=L.reduce((a,b)=>a+b,0);if(!n)return;
  const H=Array(q).fill(0);
  function board(i,sum){
   if(i===d){for(let u=0;u<q;u++)H[(n*u+sum)%q]++;return;}
   for(let b=0;b<powers[i];b++)board(i+1,sum+L[i]*b);
  }
  board(0,0);
  if(H.some(v=>v!==N/q))throw Error([p,h,r,L,H]);
  checked++;
 }
 choose([],0);return [N,checked];
}
const data=[[2,2,1],[2,2,2],[2,2,3],[2,2,4],[2,3,6],[3,2,5],[3,2,8],[3,2,9],[5,2,12]];
const got=data.map(x=>run(...x));
if(String(got)!=="4,1,8,3,16,7,64,15,2048,63,81,17,243,80,2187,161,625,124")throw Error(JSON.stringify(got));
```
