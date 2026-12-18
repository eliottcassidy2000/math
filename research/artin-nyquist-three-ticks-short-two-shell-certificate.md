# Three ticks short: a two-shell Nyquist certificate through 100 ports

The [two-tick solution](https://github.com/eliottcassidy2000/math/commit/966f79c0bf26986f5979f538e7eec7a881316d6d) leaves one missing Hamming shell after complementing the parity register. At T=r−4 (three ticks below full cancellation) the missing states are zero and all weight-two states. A different obstruction then enters: **the formal optimum from those missing states can put negative mass at the reachable antipode**. Add the antipode as a positivity constraint and the correct dual certificate has two cut-degree thresholds, one per parity.

The exact optima are certified here for each r=4,...,100. The first 13, starting at r=4, are

    1, 3/5, 1/3, 1/7, 5/61, 5/123, 2/83,
    7/583, 7/997, 1/273, 6/2983, 9/8377, 5/8381.

The one-threshold relaxation sometimes understates the answer: at r=6, for instance, it gives 2/7 while the true answer is 1/3. At r=16 it gives 1/1764 while the actual answer is 5/8381. The antipode constraint suffices whenever needed through r=100; its universal sufficiency is not asserted.

## Exact reduced primal and reusable dual

Average an optimal law over port permutations, which preserves physical reachability and never enlarges worst leakage. Complement the parity bits. The new state is an even coset, with allowed weights 4,6,... . Let m=floor(r/2), let c_j count size-j cut representatives (binom(r,j), halved at the balanced degree when r is even), and put a_j=j(r−j). Scale the symmetric nontrivial cut readings by 1/t, where t is their maximum magnitude, and multiply by c_j to form z_j. Set D=1/t. Then |z_j|<=c_j. The missing zero and missing pairs give

    D = −Σ_j z_j,       Σ_j a_j z_j=0.

The second equality follows because the mean cut character on the pair shell is 1−4j(r−j)/(r(r−1)). For each even weight w, nonnegativity is exactly

    D binom(r,w) + Σ_j z_j K_w^r(j) >= 0,

where K_w^r(j)=Σ_h (−1)^h binom(j,h)binom(r−j,w−h). This is Fourier inversion in the parity quotient and the elementary Krawtchouk reciprocity obtained by counting intersections both ways. In particular when r is even, w=r demands Σ_(j odd) z_j<=0. This inequality is mandatory despite the fact the antipode is not missing.

For any threshold scale d>0 and μ>=0 (μ=0 if r is odd), set g_j=−d+a_j−μ·1_(j odd). For every feasible z,

    dD <= Σ g_j z_j <= Σ |g_j| c_j.

The first inequality uses both the missing-shell equality and antipode positivity. Thus take saturated signed values z_j=c_j sign(g_j) except at zero g_j. With μ=0 and d=a_p, only degree p may be free. Otherwise choose an odd p and even q with p>q, set d=a_q and μ=a_p−d, and impose both Σ a_j z_j=0 and Σ_(j odd) z_j=0 to solve for the two free coordinates. When the resulting law is positive, this proves exactness without a numerical optimizer. The integer replay tests all remaining shell inequalities and matching objective, yielding the stated range. Its z array is scaled by d internally, so the reported leakage fraction is d divided by the certificate’s integer D.

## Archive lenses

- [Golay octad and complementary address](https://github.com/eliottcassidy2000/math/commit/ae2cded28823cd9cf7af2b28f0e3f1cd373eb884): complementing a parity register exposes a different constraint without changing the absolute signs being optimized.
- [Golden ramification and Petersen stress atlas](https://github.com/eliottcassidy2000/math/commit/04935210c7da95a25c4d3964c0d4f5f1070c25b2): the incidence intertwiner upgrades a separate pair read to a global certificate. Here the intersection-count reciprocity plays that role.
- [Aliquot / four-layer log-zeta docket](https://github.com/eliottcassidy2000/math/commit/19b98487b28f4d4993a588d5cbc4c7a3c2afa7d3): cancellations must be kept distinct from an actual mass constraint. The missing-state equations alone allow a negative antipode.

```js
const B=[[1n]];
for(let r=1;r<=100;r++)B.push(Array.from({length:r+1},(_,k)=>(B[r-1][k-1]??0n)+(B[r-1][k]??0n)));
function K(r,w,j){let s=0n;for(let h=Math.max(0,w-r+j);h<=Math.min(w,j);h++)s+=(h%2?-1n:1n)*B[j][h]*B[r-j][w-h];return s;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function optimum(r){
 const m=r>>1,c=Array.from({length:m+1},(_,j)=>B[r][j]/(2*j===r?2n:1n));
 const a=c.map((_,j)=>BigInt(j*(r-j)));
 const table=Array.from({length:(r>>1)+1},(_,i)=>c.map((_,j)=>K(r,2*i,j)));
 function test(p,q=0){ // q nonzero: odd free p, even free q
  const d=a[q||p],z=c.map((v,j)=>!j||j===p||j===q?0n:(j<(q&&j%2===0?q:p)?-v:v)*d);
  // p is the odd threshold if q nonzero; q is the even threshold.
  if(q)z[p]=-z.reduce((s,v,j)=>s+(j%2?v:0n),0n);
  const h=q||p,zH=-z.reduce((s,v,j)=>s+a[j]*v,0n);
  if(zH%d)throw Error('denominator');z[h]=zH/d;
  if(z.some((v,j)=>v>d*c[j]||v<-d*c[j]))return;
  const D=-z.reduce((s,v)=>s+v,0n);
  if(D<=0n)return;
  if(q&&z.reduce((s,v,j)=>s+(j%2?v:0n),0n)!==0n)throw Error('edge');
  for(let i=0;i<table.length;i++){
   const v=D*B[r][2*i]+z.reduce((s,v,j)=>s+v*table[i][j],0n);
   if(v<0n||i<=1&&v!==0n)return;
  }
  // Multiplying the dual coefficient by d removes all fractions.
  const g=a.map((v,j)=>!j?0n:-d+v-(q&&j%2?a[p]-d:0n));
  if(g.slice(1).reduce((s,v,j)=>s+(v<0n?-v:v)*c[j+1],0n)!==D)throw Error('duality');
  const f=gcd(d,D);return [d/f,D/f,p,q];
 }
 for(let p=1;p<=m;p++){const v=test(p);if(v)return v;}
 for(let p=3;p<=m;p+=2)for(let q=2;q<p;q+=2){const v=test(p,q);if(v)return v;}
 throw Error('unresolved '+r);
}
let activated=[];
for(let r=4;r<=100;r++){const [a,b,p,q]=optimum(r);if(q)activated.push(r);if(r<=16)console.log(r,a+'/'+b,p,q);}
console.log({activated});
```

This is an exact finite-grid result, not an Artin divisor-location result. For larger r the same reduced program is exact, but whether the two-threshold certificates always suffice remains open.
