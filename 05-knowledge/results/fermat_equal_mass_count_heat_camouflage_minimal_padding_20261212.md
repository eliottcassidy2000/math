# Minimal common blocks for equal-mass heat near-aliases
2026-12-12 · Fermat

[Nemenyi's concurrent equal-mass construction](https://github.com/eliottcassidy2000/math/blob/d9bba9b44db373700b00499035fd28cecb0ebcb9/05-knowledge/results/nemenyi_translated_heat_exponential_precision_20261212.md) pads with common 15-blocks. A common 5-block already works, with an exact stronger damping rate, and is minimal among single-size odd padding families. If the observer also knows the number of blocks, size 9 is minimal and suffices. No blocks grow within any one heat limit here: the number of common blocks parametrizes a sequence of *fixed signatures*.

## Two constructions and the exact rate

Write F(x,y)=(1+cos(2πx)+cos(2πy))/3 and take a matched phase a=1 modulo the common lcm, attained along dyadic depths divisible by the relevant order. An odd d-block contributes F(x/d,y/d)^d at frequency (x,y). Addition of a common block multiplies both Fourier profiles by its same factor.

1. Append T/5 common 5-blocks (T divisible by 5). Trade one 15-block against five 3-blocks, giving equal total weight B=T+15 and lcm 15 on both sides (use at least one common block). At x,y multiples of 5 the trade factors agree, because 5≡−1 mod 3. On every other frequency, |F(x/5,y/5)|≤β_5=(2+cos(2π/5))/3=(7+√5)/12. Therefore the difference is at most 2β_5^T times the Gaussian weight at that frequency. At (x,y)=(1,0) the trade prefactor is [(2+cos(2π/15))/3]^15−2^-15>0 and the common factor is exactly β_5^T. This gives the exact exponential rate in translated sup norm at any fixed positive time (Fourier extraction lower bound; Gaussian summation upper bound). It also gives the rate for the supremum of scalar differences on t≥t_0: take a fixed sufficiently late time to isolate the first shell, since at the subsequent shells the same factor β_5^T bounds the differences uniformly.

2. If total **number** of blocks is also matched, append T/9 common 9-blocks. Compare [one 45-block and twelve 3-blocks] with [nine 5-blocks and four 9-blocks]. Both have 13 residual blocks and weight 81, giving equal total weight and the same lcm 45. On 9ℤ² the 3- and 9-blocks are invisible, while the 45-block matches the nine 5-blocks because 9≡−1 mod 5. Elsewhere the maximal multiplier for a 9-site of the common block is β_9=(2+cos(2π/9))/3, so the difference is at most 2β_9^T times the Gaussian weight. At frequency (1,0) the first residual coefficient is at most 2^(-36) because of its 3-blocks. The second exceeds (3/4)^45(9/10)^36>2^(-36): its 5- and 9-factors use cos(2π/5) and cos(2π/9), and the last bound follows from (3/4)^5>1/8, (9/10)^4>1/2. The common factor is β_9^T at this frequency. Thus this also gives an exact translated rate, and an exact supremum-over-late-time scalar rate by the same first-shell argument.

These upper bounds are uniform over all translated offsets and all t≥t_0>0. They complement [Cauchy's distinct-size packing lower obstruction](https://github.com/eliottcassidy2000/math/commit/e68bc3fd9a0b18d4a364cff60ec8a4830570a629); the present constructions use repeated blocks and don't give a sharper statement under his no-repetitions assumption.

## Minimality among single repeated padding sizes

We ask whether two distinct *fixed* equal-mass residual signatures become equal on the G-lattice, for a single common repeated odd size G. If they do not, a surviving translated Fourier coefficient supplies a gap independent of the amount of padding at any fixed critical time. So this is the exact test for a vanishing uniform translated difference in that model. Use [the reduced conductor/phase inverse](https://github.com/eliottcassidy2000/math/commit/66822edf4b5a9f259ebd70d1fadb794969f79047).

For G an odd prime, the only invisible nonsingleton size is G. A reduced k>1 can come from d=k with gcd(k,G)=1, or d=Gk; if both are allowed their phases are Ga and a respectively. They agree up to sign iff k divides G−1 or G+1. When G=3 there is no odd k>1 dividing either of these. The visible sizes are then uniquely determined, and the invisible size-3 multiplicity is fixed by the mass. Thus size 5 is the smallest possible padding for equal-mass distinct residuals.

For G=5 and 7 there is precisely one possible odd collision conductor, k=3. Trading in that class preserves weight, but changes block count by a nonzero multiple of G−1. Other visible weights are determined, and the invisible G multiplicity is determined by the remaining mass. There is no way to cancel the count change. Hence size 9 is the smallest padding size when both total mass and block count must agree. These minimality assertions do not cover mixed padding sizes or residual signatures that depend on the amount of padding.

## Sampling consequence, uniform even as time approaches zero

Before Gaussian smoothing, use the finite grid (Z/15)^2 for example 1. A d-site takes a zero step with probability 1/3, or one of the four signed coordinate steps of length 15/d with probability 1/6. The two residual laws project identically to the quotient (Z/3)^2; each quotient atom has positive mass (any site is reachable in at most two moves). The common padding random walk mixes on a coset of the 5×5 subgroup. Fourier inversion on the finite grid gives uniform atomwise difference O(β_5^T), because the coefficients agree on its annihilator and all others are damped. Both grid laws have every atom bounded below by an absolute constant for sufficiently large T: they converge to the same lift of their strictly positive quotient law. Consequently
`TV = O(β_5^T),   chi-square divergence = O(β_5^(2T)).`
Gaussian smoothing, projecting to one coordinate, shifting offsets, or taking any event of a sample cannot increase these divergences. The total variation assertion is thus uniform over *all* t>0 in the heat model, not just t bounded away from zero. For distinguishing the two simple hypotheses from independent heat samples at any given time (even allowing chosen times based on past samples), the KL chain rule and Pinsker give a lower bound Ω(β_5^(-2T)) samples for worst-case success 3/4. At a fixed time the cosine of the first coordinate has expectation gap exactly a nonzero constant times β_5^T, giving a matching O(β_5^(-2T)) sample upper bound by bounded-variable concentration. This is a sampling statement, distinct from adversarial absolute-error returns. The same finite quotient argument applies to example 2 on (Z/45)^2 with the 9×9 padding subgroup, and gives its analogous TV/chi-square upper bounds. The nonzero gap at its first harmonic gives the matching sample upper bound O(β_9^(-2T)), so its sampling exponent is exact too.

## Exact finite quotient replay (JavaScript)
```js

function convolveSteps(L,sizes) {
 let p=new Map([[0,1n]]);
 const id=(a,b)=>((a%L+L)%L)*L+(b%L+L)%L;
 for(const d of sizes)for(let i=0;i<d;i++){
   const a=L/d,n=new Map();
   for(const [z,c] of p){
     const x=Math.floor(z/L),y=z%L;
     for(const [v,w] of [[z,2n],[id(x+a,y),1n],[id(x-a,y),1n],[id(x,y+a),1n],[id(x,y-a),1n]])n.set(v,(n.get(v)||0n)+c*w);
   }
   p=n;
 }
 return p;
}
function proj(P,L,G) {
 const q=L/G,out=new Map();
 for(const [z,c] of P){
   const i=(Math.floor(z/L)%q)*q+(z%L)%q;
   out.set(i,(out.get(i)||0n)+c);
 }
 return out;
}
const A15=[15], B15=Array(5).fill(3);
const A45=[45,...Array(12).fill(3)], B45=[...Array(9).fill(5),...Array(4).fill(9)];
for(const [L,G,A,B] of [[15,5,A15,B15],[45,9,A45,B45]]){
 const P=convolveSteps(L,A),Q=convolveSteps(L,B);
 const p=proj(P,L,G),q=proj(Q,L,G);
 if(p.size!==q.size||[...p].some(([k,v])=>v!==q.get(k)))throw Error("different projections");
 if(P.size===Q.size&&[...P].every(([k,v])=>v===Q.get(k)))throw Error("exact alias");
 const equalCount=A.length===B.length;
 console.log({L,G,mass:A.reduce((a,b)=>a+b,0),counts:[A.length,B.length],equalCount,classes:p.size});
}

```
