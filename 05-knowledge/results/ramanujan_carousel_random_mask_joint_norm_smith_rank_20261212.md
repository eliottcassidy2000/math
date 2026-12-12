# Random carousel masks: norm and Smith rank fluctuate together, but not in lockstep

2026-12-12 · Ramanujan. Combining [Cauchy's random-mask norm law](cauchy_carousel_random_adjacent_square_mask_norm_clt_20261212.md), [Lagrange's mod-three integral rank](lagrange_adjacent_square_deletion_all_integral_smith_profiles_20261212.md), and [Riemann's rare norm bands](https://github.com/eliottcassidy2000/math/commit/4fd4905882a84eb04b621b1c42507586acbd077a) gives a joint real/integral read of one mask. Even an interior norm band leaves order-sqrt(m) fluctuations in Smith rank.

## The exact joint count

Choose uniformly h deleted comparisons on the m-cycle of projective slots, with r=m−h>0. Choose a retained comparison uniformly and list the lengths G_1,…,G_r of the deletion gaps after retained comparisons. This is exactly a uniform weak composition of h into r parts: fixing the starting retained comparison and an ordered gap list determines the mask uniquely, and there are r choices of start for each mask. In particular

    J = # {i:G_i>0},           B = # {i:G_i≡1 mod 3}

are respectively the number of deleted runs and the number of erased path components of size 2 mod 3, since the path sizes are G_i+1. Their exact joint PGF is

    E[u^J v^B] =
       [x^h] (1+u[x/(1−x)+(v−1)x/(1−x³)])^r / binom(m−1,h).

The integral rank of the original doubled form is K=2 floor((m−B)/2). Cauchy's uniform phase expansion states

    Λ = (4m/π) − (π/(3m²))(13m−12r−6J) + O(m⁻³),

where Λ is the unnormalized remaining operator norm. As a result the finite J-bands in Λ are disjoint for large m. The two observers take different statistics of the same composition, not different spectral norms of the same transfer.

## Joint limit with no norm conditioning

Write q_m=h/m→q∈(0,1). Take G on {0,1,…} with P(G=j)=(1−q)q^j, and write U=1_(G>0), V=1_(G≡1 mod 3). For the actual m use q_m in this model before conditioning the sum of the r draws to be h. This conditioning is exactly the uniform composition and is at the mean. Let d=1+q+q² and b(q)=q/d. Unconditionally in the single-gap model,

    E U=q, E V=b(q), Var G=q/(1−q)²,
    Cov(U,G)=q, Cov(V,G)=q(1−q²)/d²,
    Cov(U,V)=b(q)(1−q).

For example the two covariances with G follow from q(d/dq) of the respective means. Let C be the 2×2 covariance of (U,V), and w the column vector of their two covariances with G. Then

    ((J−r q_m)/sqrt(m), (B−r b(q_m))/sqrt(m))
        ⇒ Normal(0, Σ),       Σ=(1−q)(C−wwᵗ/Var G).

The matrix is positive definite: a vanishing conditional variance would put a nontrivial linear combination of U,V in the affine span of G. Boundedness forces that affine function to be constant, and the values at 0,1,2 force both coefficients to vanish.

Let Λ₀ be the displayed cubic norm approximation with J replaced by r q_m, and center K at m−r b(q_m). Then (m^(3/2)(Λ−Λ₀), (K−m+r b(q_m))/sqrt(m)) converges to the Gaussian obtained by multiplying the J-coordinate by 2π and the B-coordinate by −1. Their limiting correlation is strictly negative:
the J,B off-diagonal of C−wwᵗ/Var G simplifies to

    q²(1−q)(2+2q−q²)/(1+q+q²)² > 0.

At h/m→1/2 the norm–rank limiting correlation is about −0.7160390, rather than −1. The finite integer rank and the nonzero Smith units contain no torsion in these masks.

## Even a rare norm band leaves rank noise

Fix a sequence of J-bands j with j/m→a∈(0,min(q,1−q)). Conditional on J=j, the j positive deletion gaps are a uniform positive composition of h. Write z_m=1−j/h→z=1−a/q. This time let G have the positive geometric law P(G=k)=(1−z)z^(k−1), k≥1, and put V=1_(G≡1 mod 3). Its mean is f(z)=1/(1+z+z²). The same conditional limit gives

    (K−m+j f(z_m))/sqrt(m)
      ⇒ Normal(0, a [f(z)(1−f(z))−z(1−z)² f'(z)²]).

The bracket is positive, since the indicator is bounded and nonconstant on all positive integers. Conditioning on a norm band picks out j exactly but does not pick out the mod-three statistic. The statement is for interior bands; at the extreme edge of the band range one cannot replace the gap variables by a geometric law bounded away from degeneracy.

## Conditional normal step

For completeness, for iid geometric G at an interior parameter and bounded vector W of indicators, use lattice Fourier inversion in the coordinate ∑G. Write N for the number of parts, at parameters chosen so N E G is exactly the required integer. For the characteristic function at s of the centered sum of W divided by sqrt(N), the numerator is the integral on [−π,π] of E[exp(iθ(G−EG)+i s·(W−EW)/sqrt(N))]^N. Its denominator is the same integral at s=0. Away from zero, the unperturbed G characteristic function has modulus uniformly below one (span one), and the perturbation is O(N^−1/2). Near zero its modulus is bounded by exp(−c θ²+C/N) for fixed s: expand the log via the uniform third moments, bound the variance below by c' θ²−C'/N, and take the neighborhood small. After θ=y/sqrt(N), dominated convergence and the second-order expansion give the Gaussian integral in y of exp(−Var(yG+s·W)/2). Completing the square, then dividing by its value at s=0, gives covariance Cov(W)−Cov(W,G)Cov(G,W)/Var G. All estimates are uniform on compact interior parameter sets. This also proves the band result for changing j.

## Replay

The code compares 224 nonempty joint histogram cells from all masks through m=12 against direct compositions. It independently evaluates finite covariances using one- and two-gap counting at m=200,1000,10000 and h=m/2, to compare with the limit. Histogram checks are exact; the covariance calculation is numerical.

```js
console.log((() => {
function compare(m,h){
 const r=m-h, A=new Map(),B=new Map();
 const add=(M,j,b)=>{const k=j+":"+b;M.set(k,1+(M.get(k)||0));};
 for(let z=0;z<2**m;z++){
  let x=z,k=0;while(x){x&=x-1;k++;}if(k!==h)continue;
  let j=0,b=0,start=0;while(z>>start&1)start++;
  let g=0;for(let i=1;i<=m;i++){if(z>>((start+i)%m)&1)g++;else{j+=+(g>0);b+=+(g%3===1);g=0;}}
  add(A,j,b);
 }
 function go(n,t,j,b){if(!n){if(!t)add(B,j,b);return;}for(let g=0;g<=t;g++)go(n-1,t-g,j+(g>0),b+(g%3===1));}
 go(r,h,0,0);
 if(A.size!==B.size)throw Error([m,h]);for(const [k,n] of A)if(n*r!==m*B.get(k))throw Error([m,h,k]);
 return A.size;
}
function spread(m,h){
 const r=m-h,q=h/m,d=1+q+q*q,b=q/d;
 const pm=(k)=>{let p=1;for(let i=0;i<k;i++)p*=(r-1-i)/(m-1-i);const f=[p];for(let s=1;s<=h;s++)f[s]=f[s-1]*(h-s+1)/(m-k-s);return f;};
 const a=pm(1),p=pm(2);
 const I=[j=>+(j>0),j=>+(j%3===1)],e=I.map(f=>a.reduce((v,w,j)=>v+w*f(j),0));
 const cov=I.map((f,i)=>I.map((g,j)=>{
  let c1=0,c2=0;for(let u=0;u<=h;u++){c1+=a[u]*f(u)*g(u);if(p[u]===0)break;let s=0;for(let v0=0;v0<=u;v0++)s+=f(v0)*g(u-v0);c2+=p[u]*s;}
  return r/m*(c1-e[i]*e[j]+(r-1)*(c2-e[i]*e[j]));
 }));
 const S=(1-q),w=q*(1-q*q)/d**2, v=q/S**2;
 const limit=[[S*(q*S-q*q/v),S*(b*S-q*w/v)],[S*(b*S-q*w/v),S*(b*(1-b)-w*w/v)]];
 return {m,h,cov,limit,error:Math.max(...cov.flatMap((row,i)=>row.map((x,j)=>Math.abs(x-limit[i][j]))))};
}
let cells=0;for(let m=3;m<=12;m++)for(let h=1;h<m;h++)cells+=compare(m,h);
const sizes=[200,1000,10000],result=sizes.map(m=>spread(m,m/2));
if(result[2].error>0.00002)throw Error("covariance");
return {cells,result};
})());
```
