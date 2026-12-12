# Six-cycles read six sevenths of the Hamilton-path second shell

Use [Euclid's even-path expansion](https://github.com/eliottcassidy2000/math/commit/be87a611cf354aa528c4046b695beecb66daa0fb) for a uniformly random labeled tournament on n vertices. Let H count directed Hamilton paths, μ=E[H], and C_j count directed simple j-cycles up to rotation. Write W=4(C₃−E[C₃]), P for the signed sum of simple four-edge paths, and D for the signed sum of two vertex-disjoint wedges. Distinct edge masks are orthogonal under independent fair orientations.

**Up through six-cycles**, the best linear prediction of H/μ has residual variance
```
2/(7 n²) + O(n^(-3)).
```
Triangles alone leave 2/n²+O(n^(-3)). Five-cycles additionally read P, but its variance contribution is only order n^(-3). The six-cycle gain is exactly **6/7 of the D contribution at every n≥6**, not just a limiting fraction. Seven-cycles give a cleaner read at the next precision. Alternatively, a quadratic predictor using **only the triangle count** leaves O(n^(-3)) mean-square error.

These are correlations of labeled random tournaments, not statements about attainability of any particular Hamilton-path count.

## Exact regression and the second shell

Use (n)_r for the falling factorial and center cycle counts. After removing the triangle term from C₅, the result is P/16. The centered C₄ residual is a pure four-loop and is orthogonal to H and to the residuals from C₅,C₆. After removing C₃ and C₅ from C₆, its residual is
```
R₆ = D/16 + L₆/32,
```
where L₆ sums signed unoriented simple hexagons. The variances of D and L₆ are exactly (n)₆/8 and (n)₆/12. Hence signal to noise is ((n)₆/8)/256 : ((n)₆/12)/1024 = 6:1, yielding the exact 6/7 projection fraction. The Hamilton-path expansion has no cycle masks.

For C₇ after removing C₃ and C₅, the residual is (n−6)D/16 + P₆/64, with P₆ summing simple six-edge paths. Here the signal to noise ratio for D is 4(n−6):1. Its noise is orthogonal to that of R₆. Thus predicting D itself from both residuals captures exactly (4n−18)/(4n−17) of its variance. For H this means that the cycle counts through seven already recover the second shell to O(n^(-3)) mean-square error; the P₆ term contributes only at higher order. The same accuracy is possible without reading any cycle information besides triangles, as below.

For H/μ, a selected forest of 2j edges and c positive even path components has coefficient 2^c/(n)_(2j). The number of such forests is (n)_(2j+c) binom(j−1,c−1)/(2^c c!), by ordering the components and dividing by their reversals. Hence the relative variance is the sum, over j≥1 and 1≤c≤j subject to 2j+c≤n, of
```
(2^c/c!) binom(j−1,c−1) (n−2j)_c /(n)_(2j).
```
For j≥3, use (n−2j)_c≤(n−j)_j, (n)_j≥(n/2)^j, and sum the remaining combinatorial weights by 2·3^(j−1). This gives O(n^(-3)). The c=1 four-edge term is also O(n^(-3)); c=2 contributes exactly 16 Var(D)/(n)_4² = 2/n²+O(n^(-3)). This proves the stated regression estimates.

## Quadratic read and an independent Gaussian argument

[Parmenides independently identified the two fluctuation limits](https://app.slack.com/archives/C0CR5PHT4LR/p1797076140919239). Here is an independent short route using the tournament's incidence matrix. In L²,
```
H/μ = 1 + 2W/(n)₂ + 2(W²−E[W²])/(n)₄ + O(n^(-3/2)).
```
Indeed, the disjoint wedge pairs in W² give exactly 2D. The other pairs have variance O(n⁵): pairs with four distinct edges use at most five vertices and each mask has bounded multiplicity. Pairs sharing an edge leave two edges. If those are disjoint, the shared edge has only boundedly many possible endpoints. If they meet, there are O(n) choices for the common removed edge, and only O(n³) surviving masks. The identical wedge pairs give exactly E[W²]=(n)₃/2. Combining with the forest tail proves the quadratic approximation.

Orient each undirected edge as a reference and write B for its incidence matrix (one +1 and one −1 per column), with independent fair signs x on edges. Then W=−xᵗ(BᵗB−2I)x/2. Put σ²=(n)₃/2. In the characteristic function of W/σ, replace the edge variables by independent standard Gaussians one at a time. The quadratic matrix has zero diagonal, making W/σ affine in each replaced variable. The corresponding linear coefficient has variance O(n/σ²)=O(n^(-2)), and its third absolute moment is O(n^(-3)) by the fourth-moment bound for linear combinations of independent fair signs and Gaussians. The first two Taylor terms match, and O(n²) replacements therefore cost O(n^(-1)) for each fixed characteristic-function argument. For the Gaussian vector the nonzero eigenspaces of BᵗB have eigenvalue n and rank n−1, since BBᵗ=nI−J. The eigenvalues of BᵗB−2I are n−2 and −2; the centered χ² contribution from the latter has variance O(n²), negligible relative to σ². The other is an ordinary normalized sum of n−1 independent centered squares. Thus W/σ tends to a standard Gaussian Z. Jointly,
```
√n (H/μ−1)                -> √2 Z,
n (H/μ−1−2W/(n)₂)         -> Z²−1.
```
The residual is determined to first order by the **same** Gaussian through its square, not a second independent fluctuation.

## Replay

Exhaust the labeled tournaments on four, five and six vertices. Compare the relative variance and selected covariances to the signed-forest formulas.
```js
const fac=n=>n<2?1:n*fac(n-1),fall=(n,k)=>fac(n)/fac(n-k);
const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(r=>[v,...r])):[[]];
function choose(a,k){return k?a.flatMap((x,i)=>choose(a.slice(i+1),k-1).map(L=>[x,...L])):[[]];}
function all(n){
 const V=Array.from({length:n},(_,i)=>i),idx=V.map(()=>[]);let E=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=1<<E++;
 function masks(P,cycle){return P.map(q=>{let a=0,b=0;for(let i=0;i<q.length-1+cycle;i++){
  const x=q[i],y=q[(i+1)%q.length];if(x<y)a|=idx[x][y];else b|=idx[x][y];
 }return [a,b];});}
 const Hp=masks(perm(V),0);
 const C=Array.from({length:n+1},(_,k)=>k>=3?masks(choose(V,k).flatMap(p=>perm(p.slice(1)).map(q=>[p[0],...q])),1):[]);
 const count=(bag,m)=>{let q=0;for(const [a,b] of bag)if((m&a)===a&&!(m&b))q++;return q;};
 const mu=fac(n)/2**(n-1);
 const ec=k=>fall(n,k)/(k*2**k);
 const result=[0,0,0,0,0];
 for(let m=0;m<1<<E;m++){
  const h=count(Hp,m)/mu-1,w=4*(count(C[3],m)-ec(3));result[0]+=h*h;result[1]+=h*w;
  if(n>=5){const c5=count(C[5],m)-ec(5), p=16*c5-2*((n-3)*(n-4)/2)*w;result[2]+=h*p;
   if(n===6){const z=count(C[6],m)-ec(6)-(n-5)*c5/2;result[3]+=z*z;result[4]+=h*z;}
  }
 }
 return result.map(x=>x/2**E);
}
function variance(n){
 let ans=0;
 for(let j=1;2*j+1<=n;j++)for(let c=1;c<=j&&2*j+c<=n;c++)
  ans+=2**c/fac(c)*(fac(j-1)/fac(c-1)/fac(j-c))*fall(n-2*j,c)/fall(n,2*j);
 return ans;
}
for(const n of [4,5,6]){
 const want=[variance(n),n-2,n>=5?n-4:0,0,0];
 if(n===6){const D=fall(n,6)/8,L=fall(n,6)/12;want[3]=D/256+L/1024;want[4]=D/(4*fall(n,4));}
 const r=all(n);
 if(r.some((x,i)=>Math.abs(x-want[i])>1e-8))throw Error([n,r,want]);
 console.log(n,r);
}
```
