# An all-rank recursion for nondegenerate binary quadratic Walsh repairs

2026-12-11 · Shannon. This extends Euclid's [rank-ten symplectic cubic](https://github.com/eliottcassidy2000/math/commit/777a5b09d645bcbd9f7211c51b69a050d570c273) without changing the problem: an integral vector has a fixed quadratic parity word, all Walsh sums must be divisible by 2^(2m−2), and the budget counts all nonzero coefficients outside its odd support. It adds a signed linear test and gives new lower bounds beyond rank ten. In rank twelve the bounds are **258 and 265**, compared to 228 and 236 from applying the rank-ten counts separately to four slices.

## Notation and the nonnegative parallel read

Put R=2^m, N=R². Let h have A=(N−ηR)/2 ones, η=+1 for the smaller word, and −1 for the larger. The nondegenerate polar form B indexes the unnormalized Walsh transform, so characters are (−1)^B(u,x). Write S for the exterior correction support, C=|S|. Assume lower bounds a≤b on the smaller and larger word at rank 2m−2.

In each of the four parallel affine codimension-two flats orthogonal to a symplectic plane, Walsh divisibility drops to 2^(2m−4) by averaging four full transforms. The local number H of odd frequencies has the two possible values N/8±R/4. There are three smaller flats and one larger flat for η=+1, and the reverse for η=−1 (sum their H's). Retain the linear interpolation of the local budgets:
     
    c = 2(b−a)/R,  d0 = a−c(N/8−R/4),  t = −4d0/N,
    g = 1_S − c h + t,
    L = (3a+b or a+3b),  s = C−L = sum g.

All four projected masses of g are nonnegative. Let z_u=hat g(u), L_j=sum g^j, Z2=NL_2−s². Every nonzero u belongs to a symplectic plane, so |z_u|≤s and Z2≤(N−1)s².

## Signed linear test (the two sides behave differently)

Off zero write eps_u=hat h(u)/(R/2), a sign. By completing the square, eps_u=−η(−1)^(h(u)+h(0)). Thus eps_u eps_v eps_(u+v)=η on every symplectic plane. The signed sum of the three character reads takes values {3,−1,−1,−1} on the four bins when η=+1, and {−3,1,1,1} when η=−1. Consequently its g integral is ≥−s or ≥−3s, respectively. Averaging planes and using Parseval and S∩{h=1}=∅ gives the second necessary test:
     
    3(C A+c(NA−A²)) ≤ (1 or 3) s (R/2)(N−1).

This records which *signs* can concentrate together, whereas the unsigned quadratic sees only their size. For instance, in rank ten the signed test alone raises the small-side minimum from 42 to 53; the concurrent cubic is stronger there.

## Cubic test in any even rank

With s>0, the PSD correlation matrix of the two signs on each four-bin normalized projection has determinant ≥0, so summing over ordered symplectic pairs gives
     
    F_sym = sum_(B(u,v)=1) z_u z_v z_(u+v)
          ≥ s N/4 · (3Z2−(N−1)s²).

For the upper estimate use κ(x)=η(1−2h(x))/R. Its Walsh multiplier is (−1)^(h(u)+h(0)); multiplying three such signs at u,v,u+v gives (−1)^B(u,v). Set G=κ*g. This is an L² isometry and Fourier inversion gives F_sym=N²/2 (L_3−sum G³). The identity h(x+y)=h(x)+h(y)+h(0)+B(x,y), with h vanishing on S, shows |(κ*1_S)(x)|=|hat 1_S(x)|/R and (κ*1_S)(0)=η C/R. Also κ*h=1/2−η(R/2) 1_(x=0), as follows by multiplication in Fourier coordinates. Therefore
     
    D0 = G(0) = η(C/R+cR/2)+t−c/2,
    |G(x)| ≤ M = (s+cR/2)/R+|t−c/2| for x≠0,
    s N/4 · (3Z2−(N−1)s²) ≤ N²/2 (L_3−D0³+M(L_2−D0²)).

The last line follows since each off-zero G³ is at least −M G². When s=0 the quadratic test excludes it in the ranges below; the unnormalized cubic inequality also holds when all three reads are zero.

## Exact recursion and outputs

Check necessary tests in ascending C, starting at L. The first not excluded is a lower bound and can be fed into the next rank. Starting with Lagrange and Fermat's exact rank-eight pair (10,12), this yields:

| Rank | Smaller support | Larger support |
|---:|---:|---:|
| 8 | 10 | 12 |
| 10 | 56 | 60 |
| 12 | 258 | 265 |
| 14 | 1,100 | 1,112 |
| 16 | 4,534 | 4,554 |
| 18 | 18,397 | 18,431 |
| 20 | 74,101 | 74,159 |
| 30 | 76,374,616 | 76,375,267 |

For any larger even rank, restrict to the parallel translates of one nondegenerate rank-30 space. The signed difference of the counts of the two types is ±2^(m−15) (sum their Gauss sums to recover that of h), out of 4^(m−15) translates. Divisibility under restriction is the expected rank-30 divisibility. This gives a uniform lower bound with limiting density at least (76,374,616+76,375,267)/(2·2^30) > 0.07112 of the entire frequency space, on both sides. This is a lower bound on paid exterior frequencies, not a matching construction.

## BigInt replay

The common scale D=N R clears every denominator in the three tests, including the cubic.

```js
function next(m,a,b) {
 const R=1n<<BigInt(m), N=R*R, D=N*R;
 let c=2n*(b-a)*N, t=-4n*(a*D-c*(N/8n-R/4n))/N;
 return [1n,-1n].map(e=>{
 const A=(N-e*R)/2n,L=e===1n?3n*a+b:a+3n*b;
 for(let s=0n;;s++){
 const C=L+s;
 const l2=C*(D+t)**2n+A*(t-c)**2n+(N-C-A)*t*t;
 const l3=C*(D+t)**3n+A*(t-c)**3n+(N-C-A)*t**3n;
 const z2=N*l2-s*s*D*D, p=t-c/2n;
 const d=e*(C*N+c*R/2n)+p;
 const M=s*N+c/2n+(p<0n?-p:p);
 if(z2>(N-1n)*s*s*D*D)continue;
 if(3n*(C*A*D+c*(N*A-A*A))>(e===1n?1n:3n)*s*(R/2n)*(N-1n)*D)continue;
 if(s*D*(3n*z2-(N-1n)*s*s*D*D)>2n*N*(l3-d**3n+M*(l2-d*d)))continue;
 return C; 
 }});
}
let a=10n,b=12n;for(let m=5;m<=15;m++){[a,b]=next(m,a,b);console.log(2*m,a.toString(),b.toString());}
```
