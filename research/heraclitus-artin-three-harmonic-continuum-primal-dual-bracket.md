# A tight certified continuum bracket for the positive three-harmonic clock

For named frequencies {0,δ,2δ}, let T_* be the minimum dimensionless horizon δN among all positive correlated clocks with exact cubic cancellation. Then

    2π · 1.27144 < T_* ≤ 2π · 1.27148.

This extends [Littlewood's 33-phase certificate](https://github.com/eliottcassidy2000/math/blob/b73928a86aa778b2146feb054533c85a83e5a928/research/littlewood-artin-three-harmonics-33-phase-certified-clock.md), [Erdős's continuous thirteen-address clock](https://github.com/eliottcassidy2000/math/blob/3728dc44f3a03f5b80b6eb97c061ae659b6090cc/research/riemann-artin-two-harmonic-continuous-eight-clock.md), and the prior [three-edge lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/546165f2c80632dfd37b87c33247db518f341481/sources/artin-three-harmonic-three-edge-lower-bound.md). The new lower certificate applies to the **entire continuous triangle**, not only to grid clocks. The bracket width is 0.00008π.

## Exactly five moments

For clock phases a,b,c≥0 with a+b+c=T, the mixed multipliers that must vanish are equivalently the nonconstant moments with port frequency names in {0,1,2}; replacing c by T−a−b only adds a fixed phase factor. The requirement is invariant under permuting all three coordinates. Average over permutations, so it suffices to annul the vector

    F=(Σcos a, Σsin a, Σcos 2a, Σsin 2a, Σ_cyc cos(a−b)).

Every two-level test is a first or second harmonic of a port or complement. The three-level tests reduce after subtracting a common 1 to exp(i(a−b)), whose imaginary part averages to zero by the swap. Conversely each coordinate of F is a real combination of required tests. To exclude smaller horizons it suffices to rule out one endpoint T: any smaller clock remains valid after raising only the unused slack, then applying permutation averaging. Compactness of the simplex of probability distributions (or Carathéodory's theorem in the five-moment space) ensures the continuum optimum is attained.

## Dual lower certificate and second-order interpolation

Let y=(510801,−1467444,−669807,−629664,1000000)/10^6. At T=2π·1.27144 the scalar D=−y·F is strictly positive everywhere. At mesh vertices a,b,c∈(T/4096) Z, the fixed-point replay below certifies D>8·10^−5 up to an explicit error <10^−15.

To see why this also excludes every off-grid clock, use the usual triangulation of the simplex cut out by the coordinate grid lines. Every point is a convex average of the vertices of its small triangle; each coordinate ranges over at most h=T/4096 at those vertices, and each pair difference over at most 2h. Taylor expand in each scalar coordinate around its mean. A variable in an interval of length L has variance ≤L²/4, so for the three single-port summands, whose second derivatives have absolute value below 6, the total interpolation error is at most 3·6h²/8. Each difference cosine has second derivative of absolute value at most one, so the three pair terms contribute at most 3h²/2. The total is below 4h²<1.6·10^−5. This proves D>0 everywhere and contradicts Ef=0 for any candidate. In particular the lower certificate is not a numerical mesh restriction.

## Primal upper certificate

At T=2π·1.27148 take time units T/800 and the six permutation orbits in the code. Form the 6×6 matrix with orbit columns (1,F); the exact weights solve A w=(1,0,0,0,0,0)^T. The determinant and all Cramer numerators are positive, giving a positive exact clock and 27 orbit atoms. (Distinct permutations contribute 6+3+3+6+6+3.)

The replay uses fixed-point scale 10^26. The written π approximation has error <10^−26 (for example use Machin's formula with alternating arctangent tails). All Taylor arguments are below 8. The degree-72 exponential tail there is <10^−35. Error propagation of each truncated recurrence is bounded by exp(8) times its fixed-point error, and a bound of 10^−17 per final matrix entry is more than sufficient. The determinant perturbation is bounded by 6!·6·4^5·10^−17, far below the verified rational determinant margin 10^−7. All sign tests therefore concern the exact trigonometric quantities.

```js
const S=10n**26n, P=314159265358979323846264338n;
function tr(i,m,p,q){
 const x=2n*P*BigInt(i)*BigInt(p)/(BigInt(m)*BigInt(q));
 let u=S,c=0n,s=0n;
 for(let j=0;j<=72;j++){switch(j%4){case 0:c+=u;break;case 1:s+=u;break;case 2:c-=u;break;case 3:s-=u;}u=u*x/(BigInt(j+1)*S);}
 return [c,s,c*c*2n/S-S,2n*c*s/S];
}
{
 const m=4096,p=127144,q=100000, D=1000000n;
 const z=Array.from({length:m+1},(_,i)=>tr(i,m,p,q));
 const f=z.map(([c,s,C,S2])=>-510801n*c+1467444n*s+669807n*C+629664n*S2);
 const g=z.map(([c])=>-D*c);
 let low=null,mark=null;
 for(let a=0;3*a<=m;a++)for(let b=a;2*b<=m-a;b++){
  const c=m-a-b,v=f[a]+f[b]+f[c]+g[b-a]+g[c-a]+g[c-b];
  if(low===null||v<low){low=v;mark=[a,b,c];}
 }
 if(low*100000n<=8n*D*S)throw Error('dual margin');
 console.log({low:String(low),mark});
}
{
 const m=800,p=127148,q=100000;
 const R=[[0,336,464],[129,129,542],[266,267,267],[0,348,452],[131,132,537],[130,130,540]];
 const cols=R.map(([a,b,c])=>[S,...[0,1,2,3].map(j=>tr(a,m,p,q)[j]+tr(b,m,p,q)[j]+tr(c,m,p,q)[j]),
   tr(b-a,m,p,q)[0]+tr(c-b,m,p,q)[0]+tr(c-a,m,p,q)[0]]);
 function det(A){if(A.length===1)return A[0][0];return A[0].reduce((v,x,i)=>v+(i%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);}
 const D=A=>det(A.map((_,i)=>A.map(c=>c[i])));
 const ds=[D(cols),...cols.map((_,i)=>D(cols.map((v,j)=>i===j?[S,0n,0n,0n,0n,0n]:v)))];
 const sign=ds[0]>0n?1n:-1n;
 if(ds.some(v=>sign*v*10n**7n<=S**6n))throw Error('primal determinant margin');
 console.log(ds.map(x=>Number(x)/Number(S**6n)));
}
```

This is a finite named-frequency and continuum-horizon result, not Artin divisor location or Artin holomorphy.
