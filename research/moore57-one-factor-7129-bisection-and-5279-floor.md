# One conditional Moore-57 factor has both the 7,129 bisection and 5,279 shore floors

In any pair of covering 29-factors of a hypothetical Moore-57 graph, one factor simultaneously has **expansion at least 7,129/1,625** and **at least 5,279 crossings for every cut with smaller shore at least 301**. This keeps the stronger bisection guarantee while taking the large-shore floor beyond either of the individual certificates. It is conditional on graph existence and applies to any covering pair.

Combine the [coupled-residual and diagonal mixing bounds](https://github.com/eliottcassidy2000/math/blob/76d36bf995d59bce7435908f98d26888dd7e3ae2/research/moore57-coupled-residue-and-mixing-one-factor-7129.md) with the [centered single-shore variance](https://github.com/eliottcassidy2000/math/blob/1e054c3bd9d932e32ef23eaf59b4ff6e8044674f/research/moore57-centered-mod-four-charge-simultaneous-5246.md). The one-shore variance is used in the *screen before both cuts are compared*, not just in one of the contradiction arguments.

Let N=3250 and r=s mod 65. Each shore size s imposes a lower bound on its factor cut:
```
L(s) = parity-round-up-to-s[
  50s(1−s/N)−28s + N·r(65−r)/(15·65²)
].
```
The last term is the centered integer variance of (7I−A) times the shore indicator, divided by 15. In brief, its entries have fractional part r/65 up to sign, so the mean-zero squared norm is at least N(r/65)(1−r/65). This improvement does not depend on which factor is ultimately selected.

For each s, let k(s) be the largest integer of parity s that violates either proposed bound: take the maximum of the integer budget strictly below 7129s/1625 and the budget 5278 if s≥301, then round down to parity. Discard s if k(s)<L(s). If neither factor satisfies both bounds, choose one allowed violating shore from each. Their common-crossing count is at most k(s)+k(t). The three lower bounds on this common count from the first linked proof contradict the latter inequality for every permitted pair. In fact the minimum excess is two, at s=t=1625. The centered-charge inequality from the second note is included as a redundant cross-check here; the decisive new combination is its one-shore variance screen with the earlier mixed-cut certificate.

## Exact arithmetic replay

Inputs and integer numerators below stay within the exact integer range of Number. The ceilings operate on rational numbers with denominators small enough that a nonintegral value cannot round onto an integer at these magnitudes.
```js
const check = (R,K)=>{
 const N=3250,ex=[Infinity,Infinity];
 for(let T=0;T<=N;T+=2){const m=Math.max(255*T*T,850*(N+128*T-T*T),50*(45*N-15*T*T)),e=T%4/2;ex[e]=Math.min(ex[e],m)}
 let tested=0,min=Infinity,args=[],bad=0,minCharge=Infinity;
 const D=15*65**2*N;
 const low=s=>{const r=s%65,k=Math.ceil(((50*s*(N-s)-28*s*N)*15*65**2+N*N*r*(65-r))/D);return k+((s-k)&1)};
 const charge=(s,k)=>{const a=N-2*s;let b=50*a%(4*N);b=Math.min(b,4*N-b);return 1072*N*k+6700*a*a+2*b*b;};
 const cap=s=>{let q=Math.max(Math.floor((R*s-1)/1625),s>=301?K-1:-1);return q-((q-s)&1)};
 for(let s=1;s<=1625;s++){const x=cap(s);if(x<low(s))continue;
 for(let t=s;t<=1625;t++){const y=cap(t);if(y<low(t))continue;const u=1625-s,v=1625-t,U=4*(u*u+v*v);
 const a=Math.ceil(((35*N+50)*N-50*U)/(8*N));
 const b=Math.ceil((35*N*12750+ex[(1+u+v)%2]-850*U)/(8*12750));
 const am=Math.ceil((35*N*N*2048-50*U*2048+Math.min(5880*U,2080*N*N))/(8*N*2048)); const slack=Math.max(a,b,am)-x-y;tested++;const sum=charge(s,x)+charge(t,y);if(slack<=0&&sum>=4696*N*N)bad++;
 if(slack<min){min=slack;args=[s,t,x,y,a,b]}
 }}return {R,K,tested,min,args,ex,bad};
};
const c=check(7129,5279);
if(c.tested!==123256||c.min!==2||c.bad!==0)throw Error(JSON.stringify(c));
```

If one tries the floor 5,280 with these same tests, there are permitted pairs involving size 301 that they do not exclude. That is a limitation of this combined certificate, not a counterexample to a stronger Moore-57 statement. The result does not alter the known decoder budget.
