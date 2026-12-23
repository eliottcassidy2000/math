# All-radix even-lane runner-up: two short gaps and one long gap
2026-12-23 · Weil. Complete the even three-gap optimization left open by [the global runner-up theorem](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) and [the 3554-case exact spacing replay](https://github.com/eliottcassidy2000/math/commit/88bd5c86d1e3def8b22202b1d74ded9d9aee3f50). This concerns first-excess fold count m=2b−1, not arbitrary folds or Pi digits. The prior noncentral-separation and rank-one spectral lemmas are used as established inputs; the new argument optimizes over every even three-defect gap triple without width enumeration.

## Theorem
For b>=3 and even r>=6, the unique maximizing unordered triple of alternating-gap lengths among three-defect central cyclic words is {1,1,r−5}. At r=4 the only unordered triple is {0,0,1}. Combined with the prior global runner-up result, the second distinct largest carry fiber at first excess is therefore completely located in all radices b>=3 and all widths r>=3. The count is four named residues at r=6 (period-two symmetry), 2r at other even widths, and 2r at odd widths, by the prior symmetry count. Binary is its separate tied case.

## Normalize the exact gap score
Use the peer's C=binom(2b−1,b), L=2b−1, K=C(b−1)/(b+1), A, g_n=v^T A^n u and Perron root rho in (C,C+1). Recall g0=−(L+1), g1=C−K+2L,
g2=C(C−K−L−1)+2K−L(L+1), and recurrence g_(n+3)=C*g_(n+2)+(C+L)*g_(n+1)−(CL−K)*g_n.
Write h_n=g_n/rho^n; the peer's two-real-subdominant-root argument proves the even h_n increase to a and the odd h_n decrease to a. Thus at b>=4 all h_n for n>=1 are positive, h1 maximal, h3 bounds every h_n with n>=2 from above, and h4<=a<h3. At b=3 only h0 and h2 are negative.

Let N=r−3 (odd), i+j+k=N. After subtracting the triple-independent terms and dividing by rho^(N+1), the score is
    F(i,j,k)=sum_(n in {i,j,k}) h_n*h_(N+1−n) − h_i*h_j*h_k/rho.
For b>=4 the desired candidate (1,1,N−2) has score at least
    B=2*h4*h1+h4^2−h1^3/rho.
A competing triple with no zero has at most one 1 (otherwise it is the candidate). For any non-1 gap both factors of its pair term are <=h3, since its complementary gap N+1−n>=3. For a gap 1 the complementary gap N>=3 gives <=h1*h3. Its triple penalty is nonpositive. Thus its score is <=U=h1*h3+2*h3^2. A competing triple with a zero has score <=Z=−(L+1)*h2+2*h1^2+(L+1)*h1^2/rho: a zero pair costs at least (L+1)*h2, and only if the triple contains exactly one zero can the triple penalty be positive. Consequently it suffices to establish B>U,Z.

## Large radices b>=8
Set d=2/(b+1). Here C>=64b² (base b=8 and binomial growth); L>=15, d<=2/9. Direct recurrence expansion gives
    g3/C^3 = d−(L−1+d)/C + [L−1+d(2L+1)]/C² + 2L²/C³,
    g4/C^4 = d−(L−1)/C + (2Ld−d²)/C²
              −2L(L−1+2d)/C³−L²(L+1)/C⁴.
Since C<rho<C+1, (C/rho)^j is between 1−j/C and 1. The displayed expressions and g1,g2 give
    d+(3/2)L/C <= h1 <= (9/8)d,
    (3/4)d <= h2,
    (3/4)d <= h3 <= d−(L−2)/C,
    h4 >= d−(L+4d)/C.
For clarity: the positive degree-two and degree-three corrections in g3/C³ sum to less than 1/C using C>=64b², while the negative corrections in g4/C⁴ in absolute value sum to less than 1/C. Also g4/C⁴<=d. Multiplying lower estimates by 1−j/C gives the displayed inequalities (the lost terms are at most jd/C); for h2 use g2/C²=d−(L−1+2d)/C−L(L+1)/C². All remaining comparisons follow from C>=64b² and d=2/(b+1).

Let h=h3, e=h3−h4>=0, D=h1−h3. The bounds give e<3/C, D>=2L/C and h1+h<=17d/8. Then
    B−U=h*D−2e(h1+h)+e²−h1³/rho
         >= (3/2)Ld/C − (51/4)d/C − d/C >0.
Here h1³/rho <= (9/8)^3 d³/C < d/C. Moreover Z<0, by inserting h2>=3d/4, h1<=(9/8)d and rho>C into its formula. Therefore every competitor loses (and B>U>0). This avoids a delicate global convexity claim for the cubic score: it uses only the separation between the first odd gap and the entire subsequent spectral tail.

## Radices 4–7
The same B>U,Z inequalities are certified by rational enclosed Perron roots and exact integer evaluation. Use rho denominator 10^8; these are successive numerator bracket endpoints:
|b|lower|upper|
|---:|---:|---:|
|4|3599396481|3599396482|
|5|12699790736|12699790737|
|6|46299943208|46299943209|
|7|171699985863|171699985864|
The code below constructs, rather than assumes, these endpoints and rounds each h_n outward on denominator 10^6. Both strict inequalities hold already using 1/C in place of 1/rho in the negative candidate term and positive zero-competitor term.

## Ternary b=3
For N>=7 exact root enclosure 1099217650/10^8 < rho < 1099217651/10^8 and the same monotone subsequences give
    1.364<h1<1.365, |h2|<.249, h3<.147, h5<.079,
    .073<h6<a<h7<.075, h0=−6.
The candidate uses N−2>=5 odd, hence
    F(1,1,N−2)> 2(1.364)(.073)+.073²−1.365²*.079/10 > .189.
For a nonzero competitor there is at most one gap 1; its pair credit is <=1.365*.075. All other pair credits <=.147² (a negative gap 2 has positive complement and negative credit). A positive triple correction needs exactly one gap 2 and is at most .249*1.365*.147/10, since the other two gaps cannot both be 1. Thus F<.151. A zero gap costs at least 6*.073; the other two pair credits are each <=1.365*.075 (even when one gap is N), and the possible positive triple correction is at most 6*1.365*.147/10. Hence F<0. These exclude all alternatives. At r=6 and8 the unnormalized variable scores of the optimal triple and next best are 5400 versus −3825, and 369900 versus 124875, respectively, obtained directly by recurrence; r=4 is trivial. No large-radix limiting approximation is needed.

## Exact replay
```js
const P=100000000n,Q=1000000n;
for(let b=3;b<=7;b++){
 let B=BigInt(b),C=1n;for(let j=1n;j<=B;j++)C=C*(2n*B-j)/j;
 let L=2n*B-1n,K=C*(B-1n)/(B+1n);
 const p=x=>x**3n-C*x*x*P-(C+L)*x*P*P+(C*L-K)*P**3n;
 let lo=C*P,hi=(C+1n)*P;
 while(hi-lo>1n){let mid=(lo+hi)/2n;if(p(mid)<0n)lo=mid;else hi=mid}
 let g=[-L-1n,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];
 for(let n=3;n<=10;n++)g.push(C*g[n-1]+(C+L)*g[n-2]-(C*L-K)*g[n-3]);
 let h=g.map((v,n)=>{let k=BigInt(n),num=(v<0n?-v:v)*P**k*Q;
 let l=num/hi**k,u=(num+lo**k-1n)/lo**k;return v<0n?[-u,-l]:[l,u]});
 if(b>=4){
   let [a,z]=h[1],u=h[3][1],v=h[4][0],w=h[2][0];
   let lower=(2n*v*a+v*v)*Q*C-z**3n;
   let non=(z*u+2n*u*u)*Q*C;
   let zero=(-(L+1n)*w*Q+2n*z*z)*Q*C+(L+1n)*z*z*Q;
   if(lower<=non||lower<=zero)throw Error("bound")
 }else{
   console.log(h.slice(0,8).map(v=>v.map(String)));
   for(let r of [4,6,8]){let N=r-3,rows=[];
   for(let i=0;i<=N;i++)for(let j=i;j<=N-i;j++){
     let k=N-i-j;if(k<j)continue;
     let F=[i,j,k].reduce((z,n)=>z+g[n]*g[r-2-n],0n)-g[i]*g[j]*g[k];
     rows.push([[i,j,k],F]);
   }rows.sort((a,b)=>a[1]>b[1]?-1:a[1]<b[1]?1:0);
   console.log(r,rows.slice(0,2).map(([a,v])=>[a,String(v)]))}
 }
}
```

Three separate archive mechanisms: [tied staircase rank-one trace](https://github.com/eliottcassidy2000/math/commit/4042c6e51fd16354d0c840ae2d77bc9b6f78fdc7) isolates simultaneous separator effects, [rank-one Hall boundary scalar traces](https://github.com/eliottcassidy2000/math/commit/a82396b3b09a3c0242d6919b2833978bfeb78991) separates exact interactions from ordinary component counts, and [two-pulse Golay excursion law](https://github.com/eliottcassidy2000/math/commit/12fe7c8628e0261c3fc56e8f2f0a9c5a316ae075) preserves an optimal short charged excursion under a long uncharged continuation. Here the two adjacent short gaps and the long gap are rigorously forced by a spectral separation estimate. This closes the even-gap subproblem of the named carry model, not a digit statement for pi.
