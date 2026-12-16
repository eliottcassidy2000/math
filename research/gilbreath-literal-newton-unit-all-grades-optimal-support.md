# Literal Newton units have optimal support at every grade

For **every integer r≥4**, there is a signed integer-address switch with exactly **2^r distinct slots**, vanishing in Newton grades 0,…,r−1 and paying **literally +1** at grade r. This is the optimum. The [parity evaluation](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md) gives the lower bound, [Littlewood's recursion](https://github.com/eliottcassidy2000/math/blob/ecbc7a8960a9ef04ff30e8059e11272f03d55e6d/research/littlewood-gilbreath-literal-newton-units-optimal-support-grades-five-eleven.md) verifies a finite ladder, and [Riemann's recipe](https://github.com/eliottcassidy2000/math/blob/7370aceb6c9c9c4e4d463e29251723e5c278e4c9/research/gilbreath-literal-newton-units-grades-twelve-fourteen.md) supplies the two grade-six seeds used below. The new ingredient is an invariant that prevents physical collisions for *all* further steps, with no beam search.

## Centered exponential jets

A grade-r unit P has P(e^x)/x^r=1+a x+O(x²), where a is its (r+1)-st Newton coefficient plus r/2. Center it by multiplying by exp(−a x), calling the result F. The centered support is the address set translated by −a; it lies in the coset Z−r/2. Reflection that preserves the unit is F(−x), with the sign factor (−1)^r on the reflected polynomial. Use the coefficient norm ||F||_R=Σ|[x^k]F|R^(−k). All these series are entire after removal of their zero at x=0.

Take a pair of grade-r centered masks F,G whose supports lie on the same side of zero, at distances greater than 1 and at most R. Write f_j=[x^j]F, g_j=[x^j]G, and put
```
       d=g₂−f₂,    N=|d|,    T=2|f₃+g₃|.
```
Assume both norms are at most 2 and the following inequalities hold:
```
       R≥10^6,    N²≥2R³,    T²≥128N³,    N⁶≥128T³.       (I)
```
Form the two uncentered children by the exponential joins
```
       H₁ = (exp(x/2)G(x)  − exp(−x/2)F(−x))/x,
       H₂ = (exp(x/2)G(−x) − exp(−x/2)F(x))/x.
```
Each numerator joins opposite support sides. The half-slot shifts cannot close the gap because both supports are at distance >1 from zero, and both parents land in the same coset Z−(r+1)/2. A common translation returns the sites to integers if desired. Division by x simply increases the recorded grade by one, not a convolution of support. Both children have constant term 1 and linear term d. Center both by multiplying by exp(−d x).

## The invariant propagates

Take R'=4N. Before recentering the two child supports lie within R+1/2 of zero. After subtracting d they lie on the same side, at distance greater than 1 and at most R'. This follows from N²≥2R³ and R≥10^6. Their normalized coefficient norms remain ≤2: each numerator has norm ≤4 exp(1/(2R))<7 at scale R. The part in H_i above 1+d x therefore has norm ≤7R³/R'²≤7/32 at scale R'. Multiplication by exp(−d x) costs at most exp(1/4)≤4/3 in this norm, giving (1+1/4+7/32)·4/3<2.

Let N',T' be the new two jet quantities of the centered children. Direct expansion gives N'=T, and
```
    c₁+c₂ = 2(g₄−f₄) − d(f₂+g₂) + d/6 + 2d³/3,
    T' = 2|c₁+c₂|,
```
where c_i is the centered cubic coefficient of child i. To see the cancellation, the uncentered quadratic coefficients have sum f₂+g₂+1/12, the uncentered cubic coefficients have sum 2(g₄−f₄)+d/4, and multiplication by exp(−dx) adds −d times the quadratic sum and 2d³/3. The difference of the quadratic coefficients is 2(f₃+g₃) in absolute value and is unchanged by the common recentering.

The error besides 2d³/3 is at most 8R⁴+4NR²+N/6, strictly below N³/6 under (I): dividing by N³, the first term is bounded by 8/(2^(3/2)√R), and the other two by 2/R and 1/(12R³). Hence N³≤T'≤2N³. Now
```
 (N')² = T² ≥ 128N³ = 2(R')³,
 (T')² ≥ N⁶ ≥ 128T³ = 128(N')³,
 (N')⁶ = T⁶ ≥ 128³ N⁹ ≥ 128(T')³.
```
This proves (I) at the next grade. Each child has exactly twice the support of a parent. No search or future disjointness test is needed. Since the consecutive scales satisfy N_(j+2) between N_j³ and 2N_j³, the construction gives an upper bound exp(O(3^(r/2))) for the support diameter. That is an existence bound, not an assertion of short or usable layouts.

## Exact seed check

Use nodes 6 and 9 (zero-based) of Riemann's recipe, both grade six. The raw supports are normalized to start at zero, with widths 10748184 and 10748186. Twice their exponential centroids is respectively −5918235801880872 and −5918236903163542. Thus both centered supports are positive and well inside R=10^16. The exact seeds give
```
 N = 16820804410392965157960538521600 / 10321920,
 T = 6418871206124084152316743963610907367848522783424512000 / 185794560.
```
In particular 1.6·10^24<N<1.7·10^24 and 3·10^46<T<4·10^46, enough for all three inequalities. For the coefficient norm, the uncentered term of index one has norm contribution <3/10, each index 2 through 8 contributes <10^(−8), and the remaining tail is at most 64W⁶(W/R)^9/(1−W/R)<10^(−30) with W<2·10^7. Thus the uncentered norm is <4/3. Centering costs at most exp(3/10)≤10/7, giving norm <2. The following reproduces the finite checks, independent of the future induction.

~~~js
const S=[
 [[36,54,72,76],[35,59,65,79]],
 [[56,84,132,138],[47,101,115,145]],
 [[36,60,90,120],[43,67,77,123]]
];
const N0=[["s",0],["s",1],["j",0,1,-65],["r",2],["s",2],["j",4,1,-21],
 ["j",3,5,-10747894],["r",6],["r",5],["j",2,8,10747896]];
const A=[];
for(const [op,i,j,d] of N0){
 let r,P;
 if(op==="s"){r=4;P=S[i].flatMap((L,a)=>L.flatMap(x=>[[-BigInt(x),1-2*a],[BigInt(x),1-2*a]]));}
 else if(op==="r"){r=A[i][0];P=A[i][1].map(([x,s])=>[-x,(-1)**r*s]);}
 else{r=A[i][0]+1;P=[...A[i][1].map(([x,s])=>[x,-s]),...A[j][1].map(([x,s])=>[x+BigInt(d),s])];}
 P.sort(([x],[y])=>x<y?-1:x>y?1:0);
 if(P.length!==2**r||new Set(P.map(([x])=>x)).size!==P.length)throw Error("collision");
 const u=P[0][0];A.push([r,P.map(([x,s])=>[x-u,s])]);
}
const R=10n**16n,abs=x=>x<0n?-x:x;
const fac=k=>Array.from({length:k},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
function seed(P){
 const s=k=>P.reduce((a,[x,e])=>a+BigInt(e)*x**BigInt(k),0n);
 if(Array.from({length:6},(_,i)=>s(i)).some(Boolean)||s(6)!==fac(6)||P.at(-1)[0]>=2n*10n**7n)throw Error("seed");
 const c=2n*s(7)/fac(7);
 if(c*fac(7)!==2n*s(7)||c>=-2n||10n*abs(s(7))>=3n*R*fac(7))throw Error("center");
 for(let k=2;k<=8;k++)if(10n**8n*abs(s(6+k))>=R**BigInt(k)*fac(6+k))throw Error("tail");
 const pow=k=>P.reduce((a,[x,e])=>a+BigInt(e)*(2n*x-c)**BigInt(k),0n);
 return [pow(8),pow(9)];
}
const U=seed(A[6][1]),V=seed(A[9][1]), D=abs(V[0]-U[0]), E=2n*abs(U[1]+V[1]);
if(String(D)!=="16820804410392965157960538521600"||String(E)!=="6418871206124084152316743963610907367848522783424512000")throw Error("seed jets");
~~~

Grade four uses the [explicit reflected quartic unit](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md), grade five uses its neighboring-mask construction in Littlewood's note, and the invariant supplies all r≥6. The analytic invariant provides unrestricted address existence, not compact spans, legal placements on a rounded board, or information about consecutive primes.
