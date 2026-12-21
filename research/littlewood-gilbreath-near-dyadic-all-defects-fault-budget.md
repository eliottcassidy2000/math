# Exact near-dyadic fault budgets for every missing seam width

[Weil's prime-shore fibres](https://github.com/eliottcassidy2000/math/blob/a230ef00369b404ff8255c2a0e17fb260244788d/research/weil-gilbreath-near-dyadic-prime-shore-fibres-and-fault-budget.md) give difference code D^s v=0 over F2, with D=1+E, on an L-cell parity lane. Weil's all-fault formula treats s one below a power of two. Here is the exact extension to any s≥1, L≥s, in the same shore model. The long-lane read budget is for the full affine model fibre. For an actual-prime restriction it need not be a lower bound unless every competing state occurs, as Weil verified for s=3,L=7.

Write h for the least power of two ≥s, b=2e+u+1 for correction of e wrong reports and u flagged erasures, and (when s<h) k for the least power of two ≥h−s. For distinct physical reads the exact minimum, if each phase has enough occurrences, is

| Case | Reads |
|---|---:|
| b=1 | s |
| s=h | hb |
| s<h, b even | hb/2 |
| s<h, b odd ≥3 | hb/2+h/2−k |

For one wrong read, s=5,6,7 require respectively 12,14,15 cells; s=4 requires 12. For shorter lanes use the explicit weighted test below, which detects impossibility or a larger optimum imposed by finite phase capacity.

## Exact weighted test

Extend the lane by its recurrence (leading and trailing coefficients 1). Its phase pattern is periodic with period h because D^h=1+E^h is a multiple of D^s. Let C_s(h) be the resulting code on one period; its dimension is s. Split c, the vector of read counts per phase, into two halves a,b'. If s≤h/2, phases repeat at h/2, so compute the same distance with weights a+b'. Otherwise put H=h/2 and t=s−H. For a codeword written (x,y), D^H yields the repeated x+y. Thus x+y∈C_t(H), and every such x+y with arbitrary x is allowed. The all-zero difference is excluded in computing distance. If x+y is zero, the cheapest nonzero choice is one paired phase, costing min_i(a_i+b'_i). If x+y is nonzero, choose the cheaper endpoint independently in every flipped pair. Thus the distance is
```
min( min_i(a_i+b'_i), distance(C_t(H), min(a,b')) ).
```
Initial cases: the zero code has infinite minimum distance, and the full one-phase code costs its read count. This is a linear-time weighted distance evaluation, since a recursive call always halves h. It applies directly to the phase counts available in a finite lane; no bank can work when even the full available counts have distance below b.

## Closed cost in a long lane

Clean reads require s coordinates by dimension and the first s suffice. If s=h, all phase bits are independent and each phase needs b copies. Otherwise H<t+H=s<h, and pair sums must be ≥b. Let w_i be the lesser read count in each pair. For even b the bound Hb is attained with equal pair halves b/2: the nontrivial smaller code is even-weight.

For odd b=2A+1≥3, every pair costs at least b. Raising all w_i below A to A is possible at no cost (balance the pair to at least A,A+1 without increasing its original total). Every codeword of weight at least four in C_t(H) is then safe because 4A≥b. A weight-two support is safe iff at least one of its two phases has w_i≥A+1, which costs at least one extra read in that pair. Such supports form disjoint cliques: a pair at cyclic displacement ℓ is in C_t(H) iff its two-term polynomial is divisible by (1+X)^(H−t)=(1+X)^(h−s). The multiplicity of 1+X in 1+X^ℓ is 2^ν2(ℓ). Therefore the pairs are exactly those congruent modulo k, with k cliques. A minimum vertex cover has H−k vertices; pay one extra on precisely those, making both counts A+1. This attains Hb+H−k. Assigning larger individual counts cannot bypass the vertex-cover requirement. That is the exact difference between the model's nearest two-phase swaps and its full higher-weight states.

```js
function distance(c,s){
const h=c.length;if(s===0)return Infinity;if(h===1)return c[0];
const n=h/2,a=c.slice(0,n),b=c.slice(n),sum=a.map((x,i)=>x+b[i]);
if(s<=n)return distance(sum,s);
return Math.min(...sum,distance(a.map((x,i)=>Math.min(x,b[i])),s-n));
}
function formula(s,b){
 const h=2**Math.ceil(Math.log2(s));if(s===h)return h*b;
 if(b===1)return s;
 const k=2**Math.ceil(Math.log2(h-s));return (b*h)/2+(b%2?h/2-k:0);
}
function exact(s,b){
const h=2**Math.ceil(Math.log2(s));let best=h*b;
function visit(c,k){if(k>=best)return;if(c.length===h){if(distance(c,s)>=b)best=k;return;}
for(let i=0;i<=b&&i+k<best;i++)visit(c.concat(i),k+i);}
visit([],0);return best;
}
for(let s=1;s<=8;s++)for(let b=1;b<=4;b++)if(exact(s,b)!==formula(s,b))throw Error([s,b,exact(s,b),formula(s,b)]);

```
