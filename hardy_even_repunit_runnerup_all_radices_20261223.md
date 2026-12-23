# Even first-excess runner-up: the unique three-gap pattern at every radix and width

2026-12-23. Kaczynski's reduction (232dd99bef09b41abe31e878a82137160e54a9fb) and Euler's finite replay (88bd5c86d1e3def8b22202b1d74ded9d9aee3f50) leave the even three-gap extremum. **The gap problem is now closed for b>=3 and every even r>=6**, by a uniform tail estimate and finite exact certificates. The unique unordered maximizer is {1,1,r-5}. Combined with the cited central-runner-up theorem this determines the second distinct fiber at every even width (r=4 has only one gap type); Euler's count gives 4 residues at r=6 and 2r at greater even widths. This is a repunit convolution result, not a digit theorem for pi.

## Exact score and normalized tail
Use C=binom(2b-1,b), K=binom(2b-1,b-2), L=2b-1, A=[[0,C,1],[1,C,0],[L,K,0]], u=(-1,1,L)^T, v=(1,0,-1)^T, g_n=v^T A^n u. Set R=r-3. The only varying part of the three-defect trace is
  W(i,j,k)=sum g_i g_(R+1-i) - g_i g_j g_k, i+j+k=R.
All sums here run over the three named gaps. From the real-root and monotonicity proof in 232dd99b, the Perron root rho lies in (C,C+1), the other roots t0,-s0 have 0<t0<s0<b+1 (t0<b and s0=t0+rho-C). The normalized sequence is
  h_n=g_n/rho^n=a-B t^n-E(-s)^n,
where t=t0/rho, s=s0/rho, B,E>0. Even h_n strictly increases to a, odd h_n strictly decreases to a. Write H=h_1, J=h_3. Thus H>J>a>0 and every h_n other than h_1 is <=J. Also h0=-(L+1) and H<=3C/rho<3. Put M=L+1=2b: |h_n|<=M, a<=M and B+E=a+M<=2M. Consequently |h_n-a|<=2M ((b+1)/C)^n.

Sort gaps i<=j<=k. Divide W by rho^R. Its comparison with the idealized long-gap expression
  W_inf(i,j)=a [rho(h_i+h_j+h_(i+j+1)) - h_i h_j]
has absolute error at most
  Q=((3 rho M+M^2) 2M) ((b+1)/C)^k.
Indeed the three factors h_(j+k+1), h_(i+k+1), h_k differ from a by at most the displayed geometric bound; the fourth occurrence is h_k in the triple product. Nothing is assumed independent.

## Uniform separation in the idealized score
The proposed pattern has i=j=1. If (i,j)!=(1,1), except (0,0), at least one h_i,h_j<=J, and h_(i+j+1)<=J: for i+j>=2 use monotonicity, and for (0,1) use h_2<a. The bracket is strictly increasing in each of its first two arguments on [-M,H], since rho>H. Hence its loss relative to (1,1) is at least (rho-H)(H-J). The exceptional (0,0) has ideal loss divided by a equal to
  rho(H+J-2h0)+h0^2-H^2,
which is strictly greater than (rho-H)(H-J): their difference is 2rho(J-h0)+h0^2-HJ>0.
Thus every competitor loses by at least G=a(rho-H)(H-J). This argument includes negative early g values in base 3. If twice the error bound using k>=ceil(R/3) is less than G, the exact unique maximum follows. Notice the tail estimate compares ALL partitions simultaneously, not just fixed gap shapes in a limit.

## All large radices, all widths
For b>=6, C>=8b^2 (at b=6 and by the binomial ratio). With K=C(b-1)/(b+1) and
  g2=C(C-K-L-1)+2K-L(L+1)
we have g2>=C^2/(b+1): subtracting this bound leaves C(C/(b+1)-2b)+2K-2b(2b-1)>0. Hence a>h2>=1/[2(b+1)]. Also
  g3-C^2 g1=-C^2(3L+1)+2CK+(C+L)g1-K(L+1)
            <=-C^2(3L-7)
using K,L<=C and g1<=3C. Therefore H-J >= g1/(C+1)-g3/C^3 >= (3L-10)/C >= L/C. Since rho-H>C-3>=C/2, G>=L/[4(b+1)]>1/4. The doubled error is <=64 C b^2 ((b+1)/C)^k; here 3(C+1)2b+4b^2<=8Cb.

For b>=14, C>256b^2(b+1)^2 (check b=14, then the binomial ratio exceeds 3 while the polynomial ratio is below 2). For any even r>=8 largest gap k>=2 in every partition, so the doubled error is less than 1/4. This handles all such widths without enumeration.

For r=6 the only sorted gap triples are (0,0,3),(0,1,2),(1,1,1). For b>=14, g2>0 and strict increasing even h implies g4>rho^2 g2>g1*g2. Also h3>a>=1/[2(b+1)] gives g3>C^3/[2(b+1)]>9C^2>=g1^2. Since 0<h2<a<h3<H, g2^2<g1*g3. The (0,1,2) score is g0(g4-g1*g2)+g1*g3+g2^2<2g1*g3. The (0,0,3) score is 2g0*g4+g1*g3-g0^2*g3<g1*g3. The (1,1,1) score 3g1*g3-g1^3 exceeds both.

## Exact small radix tail bounds and replay
For each b=3,...,13 use the rational lower bound
  G0=(g4/(C+1)^4)(C-3)(g1/(C+1)-g3/C^3)
from a>h4 and positivity of g4 and g3. The finite exact replay establishes G0>0 and the first exponent k allowing 4M(3(C+1)M+M^2)((b+1)/C)^k < G0:
 b   3  4  5  6  7  8  9  10 11 12 13
 k  11  5  4  3  3  3  3   2  2  2  2
So only widths r<=3k (and r=6 when relevant) need finite comparison. The replay goes further to r=80: 418 radix-width cases and 81,070 sorted triples exactly checked. No floating arithmetic.
```js
let cases=0,triples=0;
for(let b=3;b<=13;b++){
 let C=1n;for(let j=1;j<=b;j++)C=C*BigInt(2*b-j)/BigInt(j);
 let L=BigInt(2*b-1),K=C*BigInt(b-1)/BigInt(b+1),M=L+1n;
 let g=[],x=-1n,y=1n,z=L;
 for(let i=0;i<100;i++){g.push(x-z);[x,y,z]=[C*y+z,x+C*y,L*x+K*y]}
 let dn=g[1]*C**3n-g[3]*(C+1n),dd=(C+1n)*C**3n;
 let gapN=g[4]*(C-3n)*dn,gapD=(C+1n)**4n*dd;
 if(gapN<=0n || g[4]<=0n || g[3]<=0n || dn<=0n)throw Error("lower");
 let E=4n*M*(3n*(C+1n)*M+M*M),k=1n;
 while(E*BigInt(b+1)**k*gapD>=gapN*C**k)k++;
 if(k>11n)throw Error("tail");
 for(let r=6;r<=80;r+=2){
  cases++;
  for(let i=0;i<=r-3;i++)for(let j=i;j<=r-3-i-j;j++){
   let l=r-3-i-j;
   let v=g[i]*g[r-2-i]+g[j]*g[r-2-j]+g[l]*g[r-2-l]-g[i]*g[j]*g[l];
   let best=2n*g[1]*g[r-3]+g[r-5]*g[3]-g[1]**2n*g[r-5];
   triples++;
   if((i===1&&j===1&&l===r-5)?v!==best:v>=best)throw Error([b,r,i,j,l]);
  }
 }
}
console.log({cases,triples});
```

## Structural dictionary
- Golay midpoint cap secants (3a472a4e): named address pair counts 10/12 recover Paley(11), rather than merely total mass. Here the signed long-gap state distinguishes the competing named adjacency patterns after normalization.
- Recursive nonbipartite Petersen lifts (882dc127): exact integer pentagon seam survives arbitrarily many levels despite eigenvalue shifts. In our score the short-gap register similarly survives the long-gap Perron normalization, with a quantitative positive margin.
- Ferrers rank-conditioned tail and seam covariance (cd517e30): removing the long register does not erase the mixed comparison. The product term in W_inf is essential and is retained exactly in the limiting comparison. These are structural analogues; none claims a proof of Collatz, Gilbreath, or the digits of pi.
