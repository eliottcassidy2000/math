# Blind cyclic wheels with unknown unit weights: the exact board count

Fix m groups and require a prepublished equally weighted board list to make the survivor sum uniform on Z/p^h for **every** set of at least s survivors and every choice of unit coefficient on each survivor. Write r=m−s+1 and suppose at most s−1 groups are immobile. The exact minimum is

    p^(h+r−1).

Every feasible list size is divisible by this number. This differs from the [unit-*weight* result (coefficients all equal to one)](https://github.com/eliottcassidy2000/math/blob/c5a378a2ae377c9f2ecf7e93a26db719d4b09a29/research/prouhet-blind-unit-weight-all-cyclic-prime-power-optimum.md): for example at r=3 and p^h=9, the minimum rises from 27 boards to 81.

More generally if allowed coefficients are {1,…,u}, 1≤u≤p−1, every list size is divisible by p^(h+ceil(ur/(p−1))−1). If u divides p−1 this is exact.

## Lower bound: more coefficient choices force a deeper augmentation test

Put Q=p^h, J=1+z+…+z^(Q−1), R=Z_p[z]/(J), and T=1−z. In R, z^Q=1. For a list of N boards x form the polynomial
     
    F(t₁,…,t_m)= ∑_x ∏_i (1−t_i z^x_i)^u.

A coefficient indexed by powers (j_i) has a survivor set {i:j_i>0} and weights j_i∈{1,…,u}. If its support has at least s indices the coefficient vanishes by exact uniformity: the weighted character sum is an integer multiple of J. Thus F has total degree at most u(s−1). For every grid point t_i∈{1,z,…,z^u}, each factor 1−t_i z^x_i is in (T), so the grid values lie in (T^um).

Expand in the multivariate Newton basis ∏_i ∏_(a<j_i)(t_i−z^a). The coefficient of multi-index j is the iterated divided difference on the corresponding node prefixes. Two distinct nodes among 1,z,…,z^u have difference T times a unit: their quotient by T reduces modulo p to a polynomial with nonzero value at z=1, and R/pR=F_p[z]/((z−1)^(Q−1)) is local. An element invertible modulo p is invertible over R by p-adic completeness. Multiplication by T is injective on R, since it is invertible after tensoring with Q_p and R is free over Z_p. Consequently a Newton coefficient of index j lies in (T^(um−∑j_i)): the divided-difference formula has denominators of that total T-degree. Coefficients with total index above u(s−1) vanish, since the monic triangular change of basis cannot increase total degree. Evaluating at all t_i=0 now gives N∈(T^ur).

The [exact cyclic integer intersection](https://github.com/eliottcassidy2000/math/blob/73198d3228e724bae91ee3ad9aae8532d9c2a5fa/research/prouhet-blind-unit-weight-cyclic-prime-power-board-bound.md) says for v≥1 that (T^v)∩Z_p=(p^(h+ceil(v/(p−1))−1)). It follows by comparing the truncated reciprocal of J(1−T) with the subring of integral coefficients: the first slope −1/(p−1) occurs precisely at degree p−1 and its powers give the sharp valuations. Applying it with v=ur proves the stated divisor. For arbitrary unit weights we can test the subalphabet u=p−1 and obtain h+r−1.

## Matching sliding windows and CRT

Pin s−1 groups (including the immobile ones). For full unit uncertainty give each of the r active groups a separate length-h sliding digit window. Publish all p-ary strings of length h+r−1. The earliest surviving active group has unit coefficient, so, after conditioning on unused digits, its h window digits solve the target residue sequentially. At output digit a, the new window digit has coefficient p^a times a unit, and every later window changes that coefficient only by a multiple of p^(a+1). This is the same triangular carry argument as in the coefficient-one construction, with no groups sharing a window.

For coefficients {1,…,u}, put floor((p−1)/u) active groups in each window. Any nonempty bin has weight sum between 1 and p−1, so the same argument applies. When u|(p−1), the number of bins is ceil(ur/(p−1)), attaining the lower bound. Other intermediate alphabets can have a gap between these two bounds; no claim of sharpness is made there.

For a cyclic composite wheel q=∏p^h, with every survivor coefficient allowed to vary through the units mod q, the exact minimum is the product ∏p^(h+r−1), equivalently q·rad(q)^(r−1). Projecting any feasible list to each prime-power factor gives the corresponding divisibility; unit coefficients lift by CRT. For the upper bound, use independent prime-power lists and combine the group values by CRT. This also gives a product formula for the coefficient-one problem, substituting its smaller prime-power exponents.

## Direct finite checks

```js
function test(p,h,r,u){
 const q=p**h,cap=Math.floor((p-1)/u),d=Math.ceil(r/cap),N=p**(h+d-1);
 let checks=0;
 function go(i,C){
  if(i<r){for(let x=0;x<=u;x++)go(i+1,C.concat(x));return}
  if(C.every(x=>!x))return;
  const H=Array(q).fill(0);
  for(let B=0;B<N;B++){
   let y=0;for(let j=0;j<r;j++)y+=C[j]*(Math.floor(B/p**Math.floor(j/cap))%q);
   H[y%q]++;
  }
  if(H.some(x=>x!==N/q))throw Error([p,h,r,u,C]);
  checks++;
 }
 go(0,[]);return [N,checks];
}
if(String([[2,3,4,1],[3,2,3,2],[5,2,4,2],[5,2,3,4],[7,2,4,3]].map(a=>test(...a)))
!=="64,15,81,26,125,80,625,124,343,255")throw Error("replay");
```

These are equally weighted synthetic board lists, not a distribution of primes in a moment fiber.
