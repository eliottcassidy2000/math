# Named medium gaps cost more than the single-cap crossing bound sees

[Euler's cap-19 wheel refinement](https://github.com/eliottcassidy2000/abstract-structures/blob/266548a35affeb569c5bd932580ffdb578ae8282/research/gilbreath-prime-wheel-19-displacement-and-crossing-budget.md) charges each completed excursion by the number of gaps beyond a cap. The independent-piece estimate loses the phase and address of the next gap. Keep both in the same wheel and charge the medium gaps *before* maximizing. This gives stricter pointwise constraints on actual consecutive primes.

In the table, all primes are >19, all gaps are ≤ the outer cap G, and B_t is the maximum absolute sign displacement allowed by the wheel through 19 with at most t gaps greater than the inner cap C. Here signs are the alternating half-gap matches, as in the [two-register wheel](https://github.com/eliottcassidy2000/math/blob/bf68f4885e354be17b159ff9c8b1626c0e4d8b27/research/gilbreath-prime-excursions-exact-caps-four-six-and-alternating-wheel.md). None of the wheel maxima is asserted to be attained by actual primes.

| C | G | B_0, B_1, B_2, B_3, B_4, B_5, B_6 |
|---:|---:|---|
| 4 | 6 | 5, 5, 8, 9, 9, 9, 9 |
| 6 | 8 | 9, 13, 18, 18, 20, 23, 27 |
| 6 | 10 | 9, 13, 18, 18, 20, 23, 27 |

For example, a height-six restart requires either one gap ≥8 or **two gap-sixes**. Height nine requires either one gap ≥8 or three gap-sixes. A height-nineteen restart all of whose gaps are at most ten requires **four** gaps in {8,10}; the independent-piece cap-six bound would charge only one. The results do not assert how often primes make any of these excursions.

## Packing actual restarts

Let C_H count completed greedy height-H first crossings on any prime stretch above 19; let N_A count gaps in a set A on that same stretch. Completed first-crossing intervals are edge-disjoint. Therefore the table yields
```
C_6  ≤ N_(≥8)  + floor(N_{6}/2)
C_9  ≤ N_(≥8)  + floor(N_{6}/3)
C_14 ≤ N_(≥10) + floor(N_{8}/2)
C_19 ≤ N_(≥12) + floor(N_{8,10}/4).
```
There is no double spending within any of these four inequalities: charge each excursion to one very large gap if present, or the required number of medium gaps otherwise. The four bounds are alternative projections, not a claim that their right sides may be pooled independently.

## Exact finite recurrence and replay

On lifted wheel units a_i use a state (i,e,t), where e is the next requested parity and t is the remaining medium-gap budget. Each allowed edge has d=a_j−a_i≤G, flips e, and consumes one unit of t iff d>C. Its weight is +1 on agreement and −1 on disagreement. Stopping costs zero. All edges increase i, and there is a wheel gap >G, so cut there and compute a backward pass at each t. Maximizing over both starting parities controls the absolute displacement. Actual prime sequences are paths even if they skip some wheel units.

```js
function wheel(ps){
 let Q=1,A=[0];
 for(const p of ps){
  const B=[];
  for(let k=0;k<p;k++)for(const a of A)
    if((a+k*Q)%p)B.push(a+k*Q);
  Q*=p; A=B;
 }
 return [Q,A];
}
function bounds(Q,A,C,G,T){
 const n=A.length, f=i=>A[i%n]+Q*Math.floor(i/n);
 const cut=A.findIndex((a,i)=>f(i+1)-a>G);
 if(cut<0)throw Error('no cut');
 let old=new Int16Array(2*n), out=[];
 for(let t=0;t<=T;t++){
  const D=new Int16Array(2*n);
  let m=0;
  for(let i=cut+n;i>cut;i--){
   const s=2*(i%n);
   let u=0,v=0;
   for(let j=i+1;f(j)-f(i)<=G;j++){
    const gap=f(j)-f(i), r=2*(j%n), w=(gap&2)?-1:1;
    if(gap<=C){u=Math.max(u,w+D[r+1]);v=Math.max(v,-w+D[r]);}
    else if(t){u=Math.max(u,w+old[r+1]);v=Math.max(v,-w+old[r]);}
   }
   D[s]=u;D[s+1]=v;m=Math.max(m,u,v);
  }
  old=D;out.push(m);
 }
 return out;
}
const [Q,A]=wheel([2,3,5,7,11,13,17,19]);
if(Q!==9699690||A.length!==1658880)throw Error('wheel size');
for(const [C,G,row] of [[4,6,'5,5,8,9,9,9,9'],
 [6,8,'9,13,18,18,20,23,27'],[6,10,'9,13,18,18,20,23,27']]){
 if(String(bounds(Q,A,C,G,6))!==row)throw Error('budget replay');
}
```

The [first-crossing tail criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/ad9d2db9fa2bced918539c4086659160939f9522/abstract-concepts/gilbreath-excursion-count-tail-test.md) motivates counting disjoint excursions rather than arbitrary favorable subintervals. [Petersen closed-bank rigidity](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) is a separate example in which keeping the named reads tightens an aggregate budget; the [Collatz excursion landing multiplicity](https://github.com/eliottcassidy2000/math/blob/1ad2808516b37550a1fa8125e2fc719182c637b2/01-canon/theorems/THM-4506-landing-multiplicity-exact-worst-case-and-recursion-saturation.md) separates a first crossing from a repeated endpoint. These fixed-height prime constraints do not yet imply a growing-scale tail estimate or the integer Gilbreath wall.
