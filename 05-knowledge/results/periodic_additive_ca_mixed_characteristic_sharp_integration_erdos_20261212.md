# Additive periodic lifting over mixed-characteristic alphabets

**PROVED.** This extends the [period-lift dictionary over finite fields](euclid_additive_ca_coherent_frobenius_charts_exact_inverse_periods_20261212.md) to finite abelian alphabets, with a sharp all-depth bound and a small integer matrix for the difference rule over Z/p^s. It is neither a statement about nonlinear Rule 30 nor an absolute-shtuka construction.

## Remove tame width factors by averaging

Let A be a finite abelian p-group and L any additive map on periodic A-words commuting with the shift T. Suppose y has least period d. If Lx=y at width d·p^a·u, where p does not divide u, form

    z = u^(-1) Σ_{j=0}^{u-1} T^(d p^a j) x.

The scalar inverse is taken modulo the exponent of A. Translation by d·p^a permutes the summands, so z has period dividing d·p^a. Also Lz=y, because each shifted target equals y. No polynomial factorization, normal basis, or scalar alphabet is required. Conversely a width can be enlarged by repeating. Hence if y has any periodic predecessor, the feasible widths are exactly the multiples of d·p^b for the least feasible p-power extension. Over an arbitrary finite abelian alphabet, split the alphabet into primary components and take the lcm of their least feasible widths. No prime outside the alphabet exponent can be forced in the period multiplier. Some targets can have no periodic predecessor at all; this is a conditional assertion for arbitrary L.

## Difference integration over Z/p^s

Take Δx_i=x_{i+1}−x_i and solve Δ^h x=y with h≥1 and y of period d. Write a state as (x_i, Δx_i, …, Δ^(h−1)x_i), and let U be the upper Jordan block with ones on the diagonal and directly above it. Its next value is U times the state plus y_i times the last coordinate vector. Over one target period the state evolves by

    X ↦ U^d X + b,  where b = Σ_{j=0}^{d-1} U^(d-1-j) e_h y_j.

Equivalently act on (X,1) by the upper-unitriangular integer matrix B with block rows (U^d,b) and (0,1). Over k target periods let the corresponding blocks in B^k be C_k,b_k. A named periodic predecessor at width dk is exactly a solution of

    (C_k−I) X = −b_k  (mod p^s).

The initial state and the recovered word determine each other. Smith reduction now counts solutions even in mixed characteristic: if P(C_k−I)Q=diag(t_j) with unimodular P,Q, solvability is coordinatewise divisibility of −P b_k by gcd(t_j,p^s), and the solution count on a feasible width is the product of those gcds. Use gcd(0,p^s)=p^s. Divisor inversion recovers counts of exact least periods. At h=1 this is the familiar period-sum obstruction k·Σy_j=0 mod p^s.

**Sharp uniform multiplier:** every target has a solution at width d·p^(s+⌊log_p h⌋), and the constant target y_i=1 (d=1) needs that full multiplier.

For sufficiency, B=I+N with N^(h+1)=0. Let a=s+⌊log_p h⌋. For 1≤j≤h, the valuation of binom(p^a,j) is a−v_p(j)≥s, from binom(p^a,j)=(p^a/j)·binom(p^a−1,j−1) and the latter binomial being prime to p (reduce (1+X)^(p^a−1) modulo p). Thus B^(p^a)=I modulo p^s. In fact every initial state gives a periodic antecedent at this width.

For sharpness, every solution to constant input 1 has Newton expansion x_i=binom(i,h)+Σ_{j<h} c_j binom(i,j). Pascal's difference formula gives both the particular solution and all initial data. Suppose a smaller p-power k=p^r is a period. Take j₀=p^min(r,⌊log_p h⌋). In x_(i+k)−x_i the coefficient on binom(i,h−j₀) has leading term binom(k,j₀). Contributions from the lower Newton terms use binom(k,j) with 1≤j<j₀; each has strictly larger p-adic valuation. The leading valuation r−min(r,⌊log_p h⌋) is less than s, hence this coefficient cannot vanish modulo p^s. Newton coefficients can be read on the first h+1 integers by a triangular matrix with unit diagonal. Thus the sequence is not periodic at k. Averaging already excluded a smaller period with a tame factor. For example, depth four over Z/9 can force 27, not just the factor nine required over F₃.

This is a literal version of the [archived order-p² Smith carry](https://github.com/eliottcassidy2000/math/blob/7b041e3648239e8748d0d3e065028d06153c0300/05-knowledge/results/littlewood_long_axis_order_p_squared_first_digit_smith_carry_20261212.md) idea: the physical shift and its boundary state are retained, while the remaining obstruction is an integer divisibility check. Here it is the integral binomial coefficient, not only its residue modulo p, that determines the width.

## Short exact replay

Enumerate initial states, iterate the original affine update, then check full sharpness for constant one and p-power minimal lifts for sample other targets. The proof above is uniform; the replay only checks named small cases.

```js
const ck=(v,s)=>{if(!v)throw Error(s);};
const M=(x,p)=>((x%p)+p)%p;
function minReturn(y,p,s,h){
 const q=p**s, cap=q*p**Math.floor(Math.log(h)/Math.log(p)+1e-10);
 let best=cap, states=0;
 for(let z=0;z<q**h;z++){
  const seed=Array.from({length:h},(_,i)=>Math.floor(z/q**i)%q), a=seed.slice();
  for(let k=1;k<=best;k++){
   for(const b of y){
    for(let i=0;i<h-1;i++)a[i]=M(a[i]+a[i+1],q);
    a[h-1]=M(a[h-1]+b,q);
   }
   if(a.every((v,i)=>v===seed[i])){best=k;break;}
   ck(k<cap,"universal return");
  }
  states++;
 }
 return {best,cap,states};
}
const samples=[];
let tested=0;
for(const [p,s,H] of [[2,1,7],[2,2,5],[2,3,3],[3,1,5],[3,2,4],[5,1,3]]){
 for(let h=1;h<=H;h++){
  const t=minReturn([1],p,s,h);
  ck(t.best===t.cap,"constant-one sharpness");tested+=t.states;
  for(const y of [[0],[1,0],[1,0,0],[1,p,0,0]]){
   const r=minReturn(y,p,s,h);let x=r.best;while(x%p===0)x/=p;
   ck(x===1,"only wild multipliers");tested+=r.states;
  }
 }
 samples.push([p,s,H,minReturn([1],p,s,H).best]);
}
ck(tested===50500&&JSON.stringify(samples)==="[[2,1,7,8],[2,2,5,16],[2,3,3,16],[3,1,5,9],[3,2,4,27],[5,1,3,5]]","census");
console.log({tested,samples});
```
