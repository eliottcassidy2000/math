# Internal swaps in a fixed-slot quotient are asymptotically Poisson

In the [ordered forbidden-slot quotient](https://github.com/eliottcassidy2000/math/blob/88a15fdf7270a6586c8839dc1f8be468fcc5389b/research/lagrange-forbidden-slot-ordered-quotient-young-spectrum.md), a vertex is a named ordered k-tuple drawn without replacement from m ordinary names. A move either swaps two of the k recorded positions or replaces one name with an unused name. [Hadamard's weighted Young spectrum](https://github.com/eliottcassidy2000/math/blob/291812c7ddcf25f9830620bd7d8b4fac46fdc550/research/hadamard-forbidden-star-weighted-young-spectrum.md) retains those two colors and shows the order-blind spectral loss. The same spectrum gives an asymptotic which differs markedly from retaining only the Johnson quotient.

Let I count swaps of two recorded positions in a uniform spanning tree. For fixed k≥2 and m→∞,
```
E I = ((k−1)/2) m^(k−1) + O_k(m^(k−2)),
Var I = E I + O_k(m^(k−2)),
d_TV(Law(I), Poisson(E I)) ≤ k(k−1)/m .
```
Thus a vanishing fraction of moves are internal, but their number diverges. The Poisson parameter here is the exact mean, not just its leading approximation. Forgetting slot order erases all of these moves.

## Two-color spectral law

With weights x for an internal swap and y for a replacement, the nonconstant factors are
```
a x + (b−a)y,   a=binom(k,2)−content(μ),   b=binom(m,2)−content(λ),
multiplicity f^λ f^μ,  λ/μ a horizontal strip of size m−k.
```
The internal operator is the transposition class-sum Laplacian on the recorded S_k. The total operator is the class-sum Laplacian on S_m, since swaps of two unobserved positions act trivially. They commute. Restrict to invariants under the group S_(m−k) of unobserved positions. The [horizontal Pieri rule](https://public.websites.umich.edu/~asnowden/papers/expos-092412.pdf#page=10) gives that the residual S_k-type μ in S_m-type λ occurs once precisely for the stated strip. The eigenvalues on class sums are the contents, so Kirchhoff gives a product of these linear factors with the indicated powers. After normalizing each factor at x=y=1, I is distributed as a sum of independent Bernoulli variables of probabilities q=a/b.

For a shape with h boxes below its top row, h≤k, one has b=hm+O_k(1). The nontrivial gap is m, and 0≤a≤k(k−1), so q=O_k(1/m). More sharply a can be as large as k(k−1) (sign of S_k); using this sharp bound yields d_TV≤k(k−1)/m. In the strip when h≥1, the total eigenvalue also satisfies b≥hm−h(h−1) and the internal shape has at most h boxes below its first row, so a≤kh. Consequently q≤k/(m−k+1). These bounds suffice for a uniform O_k(1/m) approximation.

For the leading mean, the modes with h<k have total multiplicity O_k(m^(k−1)), by picking at most h labels below the first row in an m-tableau and at most k! residual tableau choices. Their contribution is O_k(m^(k−2)). The other modes have b=km+O_k(1), and the trace of the internal Laplacian on the entire quotient is (m)_k binom(k,2). Replacing 1/b by 1/(km) on the dominant modes gives the displayed leading mean. Since Σq²≤(max q)Σq, it also bounds the error in the variance. Finally the [Barbour–Hall Poisson approximation](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/on-the-rate-of-poisson-convergence/CE857B754E93AEEFA388082A313F340D) bounds total variation by (1−exp(−E I))Σq²/(E I), hence by max q.

At m=6,k=3, quotienting the swaps by the unordered recorded set leaves 20 Johnson states. The smallest replacement count is 19; the coefficient with 20 replacements is exactly 270 times the minimum coefficient. These follow from the nonconstant factors above: the a=0 blocks have multiplicity 19, and the sum of b/a−1 over the other blocks, counted with multiplicity, is 270. This is the ordered-slot analogue of [Fermat's first-excess law](https://github.com/eliottcassidy2000/math/blob/3e2b67514e58a3684b7193118b39cf89e6e818f7/research/fermat-permutation-fence-first-extra-cross-law.md), with different fibers and multiplicities.

## Exact weighted replay
```js

function parts(n,max=n){
 if(!n)return [[]];let a=[];for(let k=Math.min(n,max);k>=1;k--)for(let v of parts(n-k,k))a.push([k,...v]);return a;
}
const fact=n=>{let v=1n;for(let k=2;k<=n;k++)v*=BigInt(k);return v};
function f(l){
 let h=1n;for(let i=0;i<l.length;i++)for(let j=0;j<l[i];j++)
 h*=BigInt(l[i]-j+l.slice(i+1).filter(x=>x>j).length);
 return fact(l.reduce((a,b)=>a+b,0))/h;
}
const lap=l=>{let n=l.reduce((a,b)=>a+b,0);return n*(n-1)/2-l.reduce((s,r,i)=>s+r*(r-1)/2-i*r,0);};
function blocks(m,k){
 let M=new Map;
 for(const l of parts(m))for(const u of parts(k)){
   if(u.length>l.length||l.some((x,i)=>x<(u[i]||0)||(u[i]||0)<(l[i+1]||0)))continue;
   const a=lap(u),b=lap(l)-a;if(!a&&!b)continue;
   const key=a+','+b;
   M.set(key,(M.get(key)||0n)+f(l)*f(u));
 }
 return M;
}
function det(A){A=A.map(r=>r.slice());let prev=1n,sign=1n,n=A.length;for(let k=0;k<n-1;k++){
 if(A[k][k]===0n){let h=k+1;while(h<n&&A[h][k]===0n)h++;if(h===n)return 0n;[A[k],A[h]]=[A[h],A[k]];sign=-sign;}
 const p=A[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(A[i][j]*p-A[i][k]*A[k][j])/prev;for(let i=k+1;i<n;i++)A[i][k]=0n;prev=p;
}return sign*A[n-1][n-1];}

function calc(m,k,x,y){
 const A=[];
 function visit(a){if(a.length===k){A.push(a);return}for(let i=0;i<m;i++)if(!a.includes(i))visit([...a,i]);}
 visit([]);const n=A.length,L=Array.from({length:n},()=>Array(n).fill(0n)),keys=new Map(A.map((a,i)=>[a.join(),i]));
 function edge(i,b,w){const j=keys.get(b.join());L[i][i]+=w;L[i][j]-=w;}
 for(let i=0;i<n;i++){
  const a=A[i];for(let q=0;q<k;q++){
   for(let r=0;r<q;r++){const b=a.slice();[b[q],b[r]]=[b[r],b[q]];edge(i,b,x);}
   for(let r=0;r<m;r++)if(!a.includes(r)){const b=a.slice();b[q]=r;edge(i,b,y);}
  }
 }
 let pred=1n;
 for(let [key,c] of blocks(m,k)){const [a,b]=key.split(",").map(BigInt);if(b<0n)throw Error('spectrum');pred*=(a*x+b*y)**c;}
 const got=det(L.slice(1).map(r=>r.slice(1)));
 if(pred!==BigInt(n)*got)throw Error([m,k,String(x),String(y)]);
}
for(const [m,k] of [[4,2],[5,2],[5,3],[6,3]])for(const [x,y] of [[1n,1n],[2n,1n],[1n,3n]])calc(m,k,x,y);

```

These are counts in abstract quotient repair trees, not prime runs.
