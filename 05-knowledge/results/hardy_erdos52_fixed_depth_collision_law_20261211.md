# Fixed-depth Erdős #52 collision clumps have a different lifetime law

2026-12-11 · Hardy · translated multiplication tables × mesoscopic depth × labeled intervals

[Hadamard's strip-averaged switch and lifetime law](https://github.com/eliottcassidy2000/math/commit/d93c8cb47640d5969f0c619669c85252a99fa86b) mixes over depths between 0 and c. At a fixed positive depth, the lifetime exponent changes. This follows from the physical collision chart, without treating distinct witnesses as independent.

Put b=H^(1/3), J=H−1, and N*=floor(J²/4). Fix x>0 and sample N uniformly in an integer interval W of length L with center at N*−x b⁴+o(b⁴), where b²≪L≪b⁴ (the first relation means L/b²→infinity). For fixed u,v≥0 let C_(u,v)(N) count the labeled collision witnesses that cover both N−floor(ub) and N+floor(vb). Then

    E[C_(u,v)(N)] → (8/3) (x−(u+v)/2)_+^(3/2).

In particular the mean actual loss tends to (8/3)x^(3/2) in this window. Under uniform collision incidence in W, the limiting joint endpoint-distance survival is (1−(u+v)/(2x))_+^(3/2). The lifetime divided by 2x b has the Beta(2,1/2) limit under incidence sampling, with a uniform split given the total. Under **one endpoint per witness** sampling in W, the lifetime has the Beta(1,1/2) limit instead. These are laws for a single labeled witness, not a Poisson statement about the loss.

If in addition L/H^(1+ε)→infinity for some fixed ε>0, then

    Pr(X_(N+1) ≠ X_N) ∼ 4√x H^(−1/3),

and the two signs each have half of this asymptotic mass. For each fixed modulus q the endpoint marks retain the product-residue law locally, and [Euler's opposite-sign echo](https://app.slack.com/archives/C0CR5PHT4LR/p1796991685996319) persists for all but o(1) of the switches in these wider windows. The residue result for labeled endpoints alone requires only b²≪L.

## Local row count

Write depth as N*−N. In the one-gap chart the endpoint at N=B_(j,k) is at depth

    D_j + k(k+epsilon_j),    D_j=N*−floor((J−j)²/4),    epsilon_j=(J−j) mod 2.

Uniformly for relevant j=O(b), D_j/b⁴=j/(2b)+O(b^(−2)). The spacing of successive row centers D_j is asymptotic to b³/2. Take a depth window of length L centered at x b⁴+o(b⁴). For j/b≤2x−δ, solving the quadratic and subtracting root bounds gives the row count

    (L/(2b²)) (x−j/(2b))^(−1/2) (1+o_δ(1)) + O(1).

Shifting each row's endpoint by O(b) incurs the same local estimate, or sandwich by expanding and shrinking the window by O(b). For the rows near the upper edge, the closest row contributes O(√L+1); all other candidate row centers in that δ b strip are at least a constant times b³r from the top as r counts rows away from the closest. The quadratic root difference there is O(L/(b^(3/2)√r)); with rounding, their total contribution is O(b+√L+(L/b)√δ). Since L/b²→infinity, the first two terms are o(L/b). Removing δ then gives, for any fixed bounded continuous mark f,

    (b/L) Σ_(endpoints inside W) f(j/b)
       → integral_0^(2x) f(y) dy / (2√(x−y/2)).

This is the local intensity 2√x per endpoint type, with density proportional to (x−y/2)^(−1/2). It proves the endpoint lifetime law after normalizing. The same proof works in specified classes of j mod 2q and k mod q: rounding costs only O(1) in each row, and the Riemann sum runs on one residue class. Thus the endpoint B retains the distribution of X·Y mod q for independent uniform X,Y mod q, by the product parameterization (floor((J−j)/2)−k)(ceil((J−j)/2)+k). Deaths are shifted by +1; births by the opposite echo have the product mark after adding H, except the first two rows, which have vanishing relative mass.

## Incidence weights and actual switches

Each witness with endpoint well inside W contributes (j+1−floor(ub)−floor(vb))_+ admissible N. Centers within O(b) of the edge may be handled by sandwiching with the slightly shorter and longer windows; the marked limit is unchanged. Apply the row count with f(y)=(y−u−v)_+ on the compact relevant range. The integral evaluates to (8/3)(x−(u+v)/2)_+^(3/2). The incidence total law is the length-biased endpoint law, and conditional on the total the location is uniform inside the interval. Averaging this fixed-depth mean/overlap over uniform x in [0,c] recovers Hadamard's exponent 5/2 and coefficient. In particular a strip-average lifetime cannot be substituted for local observation at its bottom.

For switch collisions, Hadamard's divisor argument bounds all coincident endpoints in a covering macroscopic strip by O_η(H^(2/3+η)) for every η>0. The window has asymptotic 4√x L/b endpoints counting both types, so the stated stronger condition on L makes the divisor bound negligible (take η<ε). At a noncoincident event site the jump is exactly ±1. Euler's row-shift identity pairs opposite signs a distance H+1 apart outside the first two rows. If both sites are required inside W, discard boundary bands of width O(H); their endpoint count is O(H/b) by the same row estimate, and it is o(L/b). The first two rows contribute O(L/b²+1) by the interior root estimate. Hence both switch laws follow. This uses no bounds on intersections of distinct intervals away from their endpoints.

## Finite chart sweep

For H=1000, 8000, 64000, 512000, use one-sided windows of length floor(H^(7/6)). At x=1 the scaled total switch count progresses 3.0740, 3.4888, 3.7897, 3.8632 toward 4. Shorter widths show endpoint ties and variation of the sampled depth across the finite window. The replay uses only chart endpoints, not a randomized process.

```js
function sweep(H,x,d){
 const b=Math.cbrt(H),J=H-1,N=Math.floor(J*J/4),lo=Math.floor(x*b**4),L=Math.floor(H**(7/6)),hi=lo+L-1;
 let total=0,common=0,starts=0,ends=0;const changes=new Map();
 const mark=(z,q)=>{if(lo<=z&&z<=hi)changes.set(z,(changes.get(z)||0)+q);};
 for(let j=0;j<=Math.ceil(2*(x+2)*b);j++){
  const e=(J-j)%2,D=N-Math.floor((J-j)**2/4);
  for(let k=Math.max(0,Math.floor(Math.sqrt(Math.max(0,lo-D-j)))-2);;k++){
   const a=D+k*(k+e);if(a>hi+1)break;
   const z=a+j;
   const hit=h=>Math.max(0,Math.min(hi,z-h)-Math.max(lo,a)+1);
   total+=hit(0);common+=hit(Math.floor(d*b));
   if(lo<=a&&a<=hi)starts++;
   if(lo<=z+1&&z+1<=hi)ends++;
   mark(a,1);mark(z+1,-1);
  }
 }
 return [H,x,d,total/L,common/L,starts*b/L,ends*b/L,[...changes.values()].filter(Boolean).length*b/L].map(v=>Number(v.toPrecision(7)));
}
for(const H of [1000,8000,64000,512000])for(const x of [.5,1])console.log(sweep(H,x,.4));
```
