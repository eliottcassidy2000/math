# Exact denominator budgets for balanced prime-power probe tables

This combines [the single-slot denominator price](https://app.slack.com/archives/C0CR5PHT4LR/p1796905218277789), the [sharp periodic Newton cap](https://github.com/eliottcassidy2000/math/commit/1f6f308b), and the [dyadic balanced degree discount](https://github.com/eliottcassidy2000/math/commit/854a21dc). It also gives a per-table feasibility test for monomial denominator and degree caps simultaneously.

## The balanced budget

Fix Q=p^J, 1≤b≤J, and d=p^i with 0≤i<J. A table g: Z/Q → Z/p^b is balanced if the sum in each fiber mod d is zero. Represent p^(J−b)g modulo Q by an integer-valued polynomial on every lift. The sharp worst-case degree and sharp worst-case p-denominator exponent are

    K = Q−1+(b−1)φ(Q)−d,
    T = max(0, v_p(K!)−J+1).

The *same* Newton polynomial meets both budgets for every table. A difference of indicators at distance d forces both budgets, and its denominator lower bound still holds if polynomials of unrestricted degree are permitted.

Write E for cyclic shift and x=E−1, with L=φ(Q). Balance is exactly membership in the image of E^d−1: solve by taking partial sums around each residue cycle. In the normal basis of the cyclic group ring, reducing x^Q by (1+x)^Q=1 never lowers the weight k+L·v_p(c) of c x^k. This follows from v_p(binomial(Q,i))=J−v_p(i), with unique weight-preserving replacement at i=Q/p. The lowest weight of E^d−1 is uniquely its leading monomial x^d, since the intermediate coefficients are divisible by p and d≤L. Therefore x^K(E^d−1) equals x^(K+d) modulo p^b, and x^(K+1)(E^d−1)=0. More explicitly, the final nonzero x^(K+d) is a unit times p^(b−1)x^(Q−1), witnessed by a slot indicator. This proves degree sharpness. (For the underlying binomial congruence see [Sun and Davis](https://arxiv.org/abs/math/0508087).)

For the budget upper bound, the weight inequality gives the following guaranteed valuation of the k-th Newton coefficient of the scaled table:

    J−b + max(0, ceil((k+d−(Q−1))/L)).

Subtract this valuation from v_p(k!). The result is maximized at one of the plateaus’ right ends, Q−1−d+sL for 0≤s≤b−1. If more than one plateau occurs, J≥2 and L≥p, so v_p(k!) gains at least one from endpoint to endpoint. The guaranteed coefficient valuation goes up exactly one, so the final endpoint K is a maximizer. In the witness, the Newton coefficient of order K has exact valuation J−1. Since Δ^K x^n at 0 is divisible by K! for every monomial (the quotient counts set partitions), no polynomial with smaller denominator can realize this coefficient.

## Individual tables: the finite exact test

For any table f modulo Q, let A_k be Δ^k f(0) modulo Q, computed on the periodic table, with v_p(0)=∞. It suffices to use k≤Q−1+(J−1)L. A cap H on degree and t≥0 on denominator exponent is possible **if and only if** all A_k with k>H vanish and

    v_p(A_k) ≥ min(J, max(0, v_p(k!)−t))  whenever A_k ≠ 0.

Necessity is the factorial divisibility of each monomial and vanishing above degree H. For sufficiency choose Newton coefficient lifts with those valuations (zero for zero marks), then use the binomial basis. Each individual binomial summand has coefficients of denominator exponent ≤t. The resulting polynomial is integer-valued and agrees on all lifts by the finite-difference recurrence. Thus there is no cancellation loophole, and no gain from permitting higher degree just to reduce the denominator.

## Replay

The signed pair witness is checked for p=2,3,5, all 1≤J≤3, all 1≤b≤J, and all eligible d.

~~~js
function vp(x,p){if(x===0)return Infinity;let v=0;while(x%p===0){x/=p;v++;}return v;}
function fact(k,p){let s=0;while((k=Math.floor(k/p)))s+=k;return s;}
let n=0;
for(const p of [2,3,5])for(let J=1;J<=3;J++){
 const Q=p**J,L=Q-Q/p;
 for(let b=1;b<=J;b++)for(let d=1;d<Q;d*=p){
   const K=Q-1+(b-1)*L-d, u=p**(J-b);
   let f=Array.from({length:Q},(_,i)=>i===0?Q-u:i===Q-d?u:0);
   let budget=0,last=-1;
   for(let k=0;k<=K+1;k++){
     if(f.some(Boolean))last=k;
     budget=Math.max(budget, fact(k,p)-vp(f[0],p));
     f=f.map((v,i)=>(f[(i+1)%Q]-v+Q)%Q);
   }
   if(last!==K||budget!==Math.max(0,fact(K,p)-J+1))throw Error([p,J,b,d,last,budget]);
   n++;
 }
}
console.log(n+" exact balanced table controls");
~~~
