# A 52-port all-cut block certifies a phase rate below 1.981 radians per port

There is an exact positive all-cut clock on 52 ports at total phase 101. Repeated gluing at one common marked port gives a total phase at most 101q on 51q+1 ports. In particular, if H_n is the unrestricted threshold, then

    lim (n→∞) H_n/(n−1) ≤ 101/51 = 1.98039215686… .

The limit exists by rooted subadditivity, and the singleton lower bound gives ≥π/2. This is an upper construction, not the exact 52-port optimum or a proof of the limiting constant.

## Four independently sign-certified blocks

| ports | phase horizon certified | phase per new port |
|---:|---:|---:|
| 19 | 40.01 | 2.222777… |
| 40 | 79.50 | 2.038461… |
| 48 | 94 | 2 |
| 52 | 101 | 1.980392… |

Use [Hardy’s finite moment polytope](https://github.com/eliottcassidy2000/math/blob/bc95d3ed52acf6a70cc026479978943f9e9ff908/research/hardy-artin-all-cut-exact-finite-moment-polytope.md). The witness for an orbit (k,l) is a uniform permutation of k positive times at phase b=(T−2πl)/k, with all l turns placed on any one positive port, and n−k zero times. Unused turns are positive physical time even though they disappear from the cut phases. Its averaged cut of size j is the coefficient of y^j in (1+y)^(n−k)(1+e^(ib)y)^k, divided by binom(n,j). Rotate by e^(−iT/2) and retain the real and imaginary parts for j<n/2, the real part if j=n/2. Complementary readings are conjugates in the rotated convention. Together with normalization this makes n real equations. For each row of the table the replay lists n orbit types, and proves that this linear system has strictly positive weights by exact determinant signs.

## Gluing and asymptotics

Given two clocks on p and q ports, identify one port from each and add their times at the identified port, using independent draws. The sum allocation is the sum of the two horizons. Any proper nonempty cut of the union splits at least one block, because the two blocks intersect. Its character factors by independence and the factor on that split block vanishes. This is the [marked hypergraph gluing](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1c2956bc6ecc23910d13b09acd46d0553f879659/sources/artin-four-port-weighted-product-and-cut-block-gluing.md) with a single articulation. Thus a_m=H_(m+1) is subadditive. Fekete's lemma gives lim a_m/m=inf a_m/m and in particular lets any one finite block bound the rate for all sufficiently large sizes. The singleton lower bound nπ/2 follows, for example, by summing E[x+sin x]≥(π/2) E[1−cos x] on the n marginal clocks. The bound is for physical phase, not just residues or a count of support states.

## Exact replay

Scale Q=10^190. Machin's arctangent formula uses 180 terms per series, with the first omitted term bounding the truncation. Its integer rounding error is less than 4,000/Q. After reducing arguments to [−π,π], the first omitted trig Taylor term and factorially damped integer roundoff give a per-entry error less than 10^−180, including the argument roundoff (at most 52 phase terms before folding, at most 52 folds; binomial weights form a convex combination). The same bound applies to matrices with one column replaced by the exact normalization target. For n≤52, the permutation expansion bounds the absolute error in any normalized determinant by n! n·(1+10^−180)^(n−1)·10^−180 <10^−105, since exact entries have modulus at most one. Every checked normalized sign has magnitude >10^−100. Fraction-free elimination of the augmented matrix computes all Cramer numerators with one elimination; the final Gaussian row permutation simultaneously multiplies numerator and denominator by the same sign, which is immaterial.

```js
const Q=10n**190n, abs=x=>x<0n?-x:x;
function atan(k){const a=BigInt(k);let p=a,s=0n;for(let j=0;j<180;j++){s+=(j%2?-1n:1n)*(Q/(BigInt(2*j+1)*p));p*=a*a;}return s;}
const pi=16n*atan(5)-4n*atan(239),tau=2n*pi;
function sc(x,odd){
 x%=tau;if(x>pi)x-=tau;if(x< -pi)x+=tau;
 let j=odd?1:0,t=odd?x:Q,s=t;
 for(;j+2<=360;j+=2){t=-(t*x*x)/(Q*Q*BigInt((j+1)*(j+2)));s+=t;}
 return s;
}
const bin=(n,k)=>{if(k<0||k>n)return 0n;let r=1n;for(let j=1;j<=k;j++)r=r*BigInt(n-j+1)/BigInt(j);return r};
function col(n,T,k,l){
 if(T<=BigInt(l)*tau || T>=BigInt(l+k)*tau)throw Error("residue");
 const b=(T-BigInt(l)*tau)/BigInt(k);
 const cv=Array.from({length:k+1},(_,h)=>sc(BigInt(h)*b-T/2n,false));
 const sv=Array.from({length:k+1},(_,h)=>sc(BigInt(h)*b-T/2n,true));
 let out=[Q];
 for(let j=1;j<=n/2;j++){
  let r=0n,i=0n;
  for(let h=0;h<=Math.min(k,j);h++){const f=bin(k,h)*bin(n-k,j-h);r+=f*cv[h];i+=f*sv[h];}
  out.push(r/bin(n,j));if(j*2<n)out.push(i/bin(n,j));
 }
 return out;
}
const cases=[[19,4001,[[10,0],[19,5],[12,0],[11,0],[15,0],[8,0],[13,0],[19,2],[19,3],[19,6],[19,1],[17,0],[7,0],[18,0],[19,0],[19,4],[16,0],[9,0],[14,0]]],[40,7950,[[32,0],[14,0],[40,2],[40,11],[16,0],[15,0],[27,0],[40,3],[40,6],[40,5],[40,7],[19,0],[37,0],[13,0],[40,12],[34,0],[30,0],[40,1],[29,0],[40,9],[25,0],[40,10],[28,0],[35,0],[40,8],[33,0],[40,0],[20,0],[36,0],[40,4],[23,0],[18,0],[22,0],[38,0],[39,0],[26,0],[24,0],[21,0],[31,0],[17,0]]],[48,9400,[[41,0],[18,0],[16,0],[32,0],[48,4],[20,0],[48,9],[48,12],[44,0],[48,8],[48,2],[48,1],[48,13],[31,0],[48,7],[48,0],[48,14],[43,0],[48,10],[15,0],[48,5],[46,0],[22,0],[48,11],[23,0],[27,0],[17,0],[47,0],[24,0],[25,0],[48,3],[42,0],[36,0],[48,6],[45,0],[26,0],[35,0],[37,0],[39,0],[19,0],[28,0],[33,0],[34,0],[30,0],[29,0],[21,0],[38,0],[40,0]]],[52,10100,[[19,0],[52,16],[38,0],[28,0],[52,7],[52,3],[21,0],[25,0],[43,0],[39,0],[52,11],[31,0],[52,13],[46,0],[52,1],[18,0],[40,0],[26,0],[35,0],[52,5],[48,0],[52,9],[20,0],[41,0],[29,0],[32,0],[52,14],[33,0],[52,6],[49,0],[34,0],[44,0],[52,2],[36,0],[17,0],[52,10],[52,15],[42,0],[52,4],[23,0],[24,0],[47,0],[22,0],[52,12],[50,0],[52,0],[37,0],[52,8],[51,0],[27,0],[45,0],[30,0]]]];
function solve(n,T0,orbits){
 const T=BigInt(T0)*Q/100n;
 const P=orbits.map(([k,l])=>col(n,T,k,l));
 const A=P[0].map((_,j)=>P.map(r=>r[j]).concat(j===0?Q:0n));
 let prev=1n;
 for(let k=0;k<n-1;k++){
  let p=k;for(let i=k+1;i<n;i++)if(abs(A[i][k])>abs(A[p][k]))p=i;
  [A[p],A[k]]=[A[k],A[p]];
  const u=A[k][k];if(!u)throw Error("pivot");
  for(let i=k+1;i<n;i++){for(let j=k+1;j<=n;j++){
   const z=u*A[i][j]-A[i][k]*A[k][j];
   if(z%prev)throw Error("division");
   A[i][j]=z/prev;
  } A[i][k]=0n;}
  prev=u;
 }
 const D=A[n-1][n-1], U=Q**BigInt(n);
 const N=Array(n).fill(0n);
 for(let i=n-1;i>=0;i--){
  let r=D*A[i][n];for(let j=i+1;j<n;j++)r-=A[i][j]*N[j];
  if(r%A[i][i])throw Error("back substitution");
  N[i]=r/A[i][i];
 }
 if(abs(D)<U/10n**100n||N.some(x=>x*D<=0n||abs(x)<U/10n**100n))throw Error("sign/margin");
 return [n,T0,Math.min(...N.map(x=>Number(x*10n**12n/D)/1e12))];
}

console.log(cases.map(x=>solve(...x)));
```

The [March tournament transfer matrix](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) keeps the endpoint interface explicit; here the one shared port is what makes every cut see a split block. [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) motivate retaining complementary names until the rotated symmetry is proved. The [interval Fejér certificates](https://github.com/eliottcassidy2000/math/commit/c559ff6340e5511d55dcd6fad7ec8fdd47261500) supply the same distinction between sign certificates and rounded feasibility guesses. The bounds apply to the all-cut clock model only.
