# Exact fixed-jump height edges in the Ferrers–apex metagraph

2026-12-11. In the [adjacent spine flip](gauss_ferrers_adjacent_arc_gradient_exact_target_20261211.md), prescribe the Hamiltonian count jump 2q between strong tournaments. The smallest starting count in this family is **10q+H(q−1)−2** for every q≥6, where H(a) is the one-apex count of the binary rail word of integer a. For q a power of two, q≥8, the minimum is therefore **10q−1** and the maximum is **4q²+5q/2−1**. At that same dyadic edge the low starting heights have exact slopes given by reversed binary digits (the van der Corput radical inverse). The wide-window statistics of [Gauss's spine census](gauss_ferrers_spine_flip_gap_window_harmonic_constant_20261211.md) and the fixed-jump height edge are different readouts.

## 1. The two flank variables

Write K=q−1, A=2u+ε, B=2v+η, u+v=K with ε,η∈{0,1}, requiring A,B>0 for strength. Reversal and complement allow u≤v, swapping ε and η with them. The exact start formula of the adjacent-flip construction is
    S(u;ε,η)=H(A)+H(B)+4AB+A+B+ε+η−1.
Here leading zeros in the integer word are inert. The binary recurrence is
    H(0)=1, H(2a+1)=H(a), H(2a)=H(a)+a+(a mod 2)  for a≥1.
Appending L is inert for the path count, while appending R adds all weighted earlier L inversions plus the endpoint correction. The recurrence also proves that H is odd and 1≤H(a)≤a+1: in the even update, if a is odd then the inductive bound H(a)≤a+1 can be decreased to a by parity.

If u,v≥1, then 4AB≥16uv≥16(K−1) and S≥18K−15. At u=0, ε must be one. With η=0 or 1 respectively the values are
    H(K)+11K+(K mod 2)+2,      H(K)+10K+8.
For K≥5 the latter is minimal (allowing the small ties) and is less than the interior lower bound. Its value is 10q+H(q−1)−2. In particular, an arbitrarily large jump cannot start at a height below approximately five times the jump itself in this strong adjacent-spine family. The statement is only about this family, not about all strong tournaments or all physical arc flips.

## 2. Exact dyadic monotonicity and the upper edge

Take q=2^m and denote x=u+1, y=v, so x+y=q. For 0<x<q both have exactly the same 2-valuation j. Write x=2^j(2a+1), y=2^j(2b+1). The recurrence gives the exact increment
    H(x)−H(x−1) = x−3a−(a mod 2)−1_(j=0).
For j>0 this follows by comparing the old trailing ones to the new trailing zeros; for j=0 it is the direct last-bit step.

The even-even height is S(u;0,0)=16uv+H(u)+H(v)+3K, because here K is odd. Its increment u→u+1 is therefore
    15(y−x)+3(b−a)+(b mod 2)−(a mod 2).
Before the midpoint y−x≥2 and b≥a, so this increment is at least 29. Switching on ε,η adds the terms
    ε(8v−u−(u mod 2)+2) + η(8u−v−(v mod 2)+2) + 4εη.
Their additional difference in one step has absolute value at most ten. Thus all four parity families are strictly increasing up to u=q/2−1. In particular a single admissible parity family already gives q/2−1 distinct starts, without needing a window separation argument.

At the midpoint write h=q/2, so u=h−1,v=h. The binary recurrences give H(u)=1,H(v)=h+1. The even-even value is 16h²−9h−1, and the two parity increments are 7h+2 and 7h−6 with mixed term four. Both are positive for h≥4, so the largest strong start is 16h²+5h−1=4q²+5q/2−1.

## 3. A binary lower boundary inside a parabolic bulk

For any fixed nonnegative u define w(u)=Σ_(j≥0) b_j(u)/2^(j+1), the radical inverse of its binary digits. For q=2^m sufficiently large, v=q−1−u is the m-bit complement of u. Iterating H's recurrence gives
    H(v)=q w(u)+1−Σ_(j:b_j(u)=1) [floor(u/2^(j+1)) + (floor(u/2^(j+1)) mod 2)].
Indeed every zero of v is a one of u; stripping bits from the right yields the indicated complement quotients. Thus for each fixed edge address (u,ε,η), the start is eventually **exactly affine in q**, with slope
    16u+3+w(u)+8ε−η.
At u=0 one retains only ε=1. Every family of starts with S/q bounded has bounded u after using the u≤v convention, because the product term alone is ≥16uv. Hence these are all possible limiting locations at the linear-in-q edge along dyadic jumps. The bit-reversed correction survives precisely at this scale.

For comparison, in the bulk normalize by q² and sample flank addresses u uniformly below the midpoint with a fixed parity choice, not distinct height values. For all q→∞ the normalized starts have distribution function 1−sqrt(1−z/4) on 0≤z≤4: H(A),H(B) and parity terms are O(q), and 16(u/q)(1−u/q) is the limiting height on a uniform half-interval. This law and the edge digit correction answer different questions. Neither prescribes arbitrary absolute Chan–Pak targets.

The dyadic cancellation is a carry phenomenon: equal valuations of x,y follow from x+y being a power of two. Compare the [short-boundary clone decoder](hadamard_ferrers_one_hamilton_read_exact_clone_20261211.md) and the [three-bit threshold](https://github.com/eliottcassidy2000/math/commit/6124218031cfc59de6075258370dd076343e), where the exceptional carries matter for a different measurement.

## Replay

```js
function H(a){
 let z=1;while(a){const b=a%2;a=Math.floor(a/2);if(!b)z+=a+a%2;}return z;
}
function S(q,u,e,f){
 const v=q-1-u,A=2*u+e,B=2*v+f;
 return H(A)+H(B)+4*A*B+A+B+e+f-1;
}
function digit(u){
 let z=0,b=.5;for(;u;u=Math.floor(u/2),b/=2)z+=b*(u%2);return z;
}
const rows=[];
for(let q=1;q<=1024;q++){
 const K=q-1;let lo=Infinity,hi=-Infinity;
 for(let u=0;u<=K;u++)for(const e of [0,1])for(const f of [0,1])if(2*u+e&&2*(K-u)+f){
  const h=S(q,u,e,f);lo=Math.min(lo,h);hi=Math.max(hi,h);
 }
 if(q>=6&&lo!==10*q+H(q-1)-2)throw Error(['min',q,lo]);
 if(q>=8&&(q&(q-1))===0){
  if(hi!==4*q*q+5*q/2-1)throw Error(['max',q,hi]);
  for(const e of [0,1])for(const f of [0,1])for(let u=0;u<q/2-1;u++)
   if(S(q,u+1,e,f)<=S(q,u,e,f))throw Error(['monotonic',q,u,e,f]);
  for(let u=0;u<q/2;u++)for(const e of [0,1])for(const f of [0,1]){
   const a=16*u+3+digit(u)+8*e-f;if(S(2*q,u,e,f)-S(q,u,e,f)!==q*a)throw Error(['edge slope',q,u,e,f]);
  }
  rows.push([q,lo,hi]);
 }
}
console.log(rows);
```
