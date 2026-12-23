# The next fiber below the maximum: central runner-up theorem in every radix

2026-12-23. The all-radix first-excess location theorem (39c96e14f5d71d0d2ea0fc9cbd03ac99f3faa9ee) gives the top fiber at m=2b−1. Euler's cubic trace formula (c027f56a85c57a76b64653a37ffdd17c815add3c) makes the next question precise. For every b>=3 and r>=3, the second DISTINCT largest fiber value is attained only by central words with exactly two more defects than the parity-minimal word. For odd r its location is fully explicit: the two defects have exactly one alternating adjacency between them on a shorter arc (r=3 has only one possible gap type). At even r the three-defect gap optimization below gives an exact O(r²) search over integer triples, no residue enumeration. Binary has only two distinct fiber values.

## Quantitative noncentral separation

In each convex repair bank replace the requirement of strict domination by the factor 1+1/W. For b>=9 one can take W=16b²: this was the exact replay value for 9<=b<=35. For b>=36 it follows quantitatively from the analytic proof. In the far-main case the sum of column maxima divided by g_2 C² is strictly below 1−5/(b+3); multiplying by 1+1/(16b²) still fits a convex mixture. In the near-main case allocate each outside column (1+1/W) H_e/(g_2 C²), so their total <=(1+1/W)4T/g_2. With the previous constants, the residual main gain divided by C² is at least
  g_6(1−g_1)−T[1+(1+1/W)4/g_2]
  > (0.6−(37/400)(6+5/W))/(b+1) > 0.04/(b+1) > 2/W.
Since each old entry is at most 2C² this proves the desired factor in every column.

For b=4,...,8 the following W choices give a stronger certified local bank (all checks exact):
- b=4, W=16: 130 forbidden triples, 12 failures extended RIGHT to 48 distinct quadruple sums, all certified.
- b=5, W=96: all 276 triples certified.
- b=6, W=512: 48 forbidden pairs, same 4 failures as before, 30 right-extended triples all certified.
- b=7, W=3136: previously certified pairs and left-extended triples.
- b=8, W=4096: previously certified pairs and right-extended triples.
- b=3, W=48: 36 forbidden triples, 24 failures extended RIGHT to 66 quadruple sums, all certified.
The cases with too few physical positions to add the named neighbor are directly enumerated below.

Therefore in all covered lane counts F_noncentral <= F_max/(1+1/W).

## Compare with two more central defects

For b>=4, the exact central hard-core interval polymer expansion (5c3d29c288bc6f733b9584b4cc4db4102c66c44b) bounds the log-ratio after toggling any two adjacency defects. Let C=binom(2b−1,b), z=(2b−1)/C, alpha=(b−1)/(b+1). Each selected singleton changes by (1−alpha)/C. At length l>=2, at most l intervals span one selected adjacency, and each absolute activity change is <=z^(l−1)/C. The logarithmic partition derivative lies in [0,1]. Thus any central word obtained from a maximal word by adding two defects has log-loss at most
  H_b=(2/C)[ (1−alpha)+(1−z)^(-2)−1 ].
For b=4,...,8 exact cross multiplication gives H_b<1/(W+1)<=log(1+1/W). For b>=9 one may use the weaker 2/[C(1−z)^2], which is <1/(16b²+1) because C>=64b² and z<1/4 (both follow at b=9 and persist by the binomial ratio). Hence these two-extra-defect central words all strictly beat every noncentral target. Any central word with still more defects can strictly improve by removing two, by the earlier central theorem. The second distinct value must therefore be central with exactly two extra defects.

### Ternary comparison

For b=3, D=[[1,10,0],[0,10,1],[0,5,5]], A=[[0,10,1],[1,10,0],[5,5,0]]. Use candidate trace tr(DAD A^(r−3)) for odd r>=5 and tr(DADAD A^(r−5)) for even r>=6. Multiply each candidate by 49 and subtract 48 times the corresponding optimum. As a function of the displayed trailing A exponent n, these two sequences start respectively
  −155,6565,57475,680200,...
  43420,788950,7890325,88783600,...
and obey f_(n+3)=10 f_(n+2)+15 f_(n+1)−45 f_n. The positive tail in each case has successive ratios >=3, initially by the listed values, then inductively since 15 f_(n+1)−45 f_n>=0. So the candidate exceeds 48/49 times optimum at all such r. The W=48 matrix repairs force every noncentral below it. For r=3,4 use direct convolution. The ternary central strict defect-removal theorem applies as before.

## Exact gap score and odd runner-up

For general b>=3 let K=binom(2b−1,b−2), L=2b−1, D=[[1,C,0],[0,C,1],[0,K,L]], A=[[0,C,1],[1,C,0],[L,K,0]], and
  A−D=u v^T, u=(-1,1,L)^T, v=(1,0,-1)^T.
Set g_n=v^T A^n u. Write U=tr(A^r). In an odd length r the two defects with k intervening alternating adjacencies on one arc have exact trace
  U−2g_(r−1)+g_k g_(r−2−k).
For even r with the three alternating-gap lengths i,j,k>=0, i+j+k=r−3 the exact trace is
  U−3g_(r−1)+sum_(a in {i,j,k}, with multiplicity) g_a g_(r−2−a)−g_i g_j g_k.
These are rank-one expansion identities on the marked cycle (no independent defect approximation). The even score can be maximized by enumerating O(r²) triples, with all g values from the cubic recurrence.

For the odd score one can solve the gap optimization. The characteristic polynomial p(lambda)=lambda³−C lambda²−(C+L)lambda+CL−K has three distinct real roots: Perron rho>C, positive root t_0 and negative root −s_0, with s_0>t_0>0 since t_0−s_0=C−rho<0. For b>=4 this follows from p(0)>0, p(2)>0, p(b)<0, p(C)<0, p(C+1)>0; the b=4 endpoint check p(2)=8 is direct, and b>=5 uses C>=b² and K<C. For b=3 check t_0 in (3/2,8/5), the negative root and rho in (C,C+1).

The rank-one resolvent numerator is
  q(lambda)=−(L+1)lambda²+[2(C+L)+CL−K]lambda−2(CL−K).
Indeed q is the coefficient of the rank-one perturbation in det(lambda I−A+s u v^T). Thus g_n=sum_root q(lambda)/p'(lambda) lambda^n. At the negative root q<0 and p'>0; at the smaller positive root q>0 and p'<0. The positive numerator at t_0 follows by concavity from q(2)=4C−4>0 and q(b)>0 for b>=4 (use C>=b²); at b=3 use the endpoints 3/2 and 8/5 instead. Consequently
  g_n/rho^n = a−B t^n−E(−s)^n,
with B,E>0 and 0<t<s<1.

The even subsequence strictly increases. The odd subsequence strictly decreases: it suffices to check g_3<rho² g_1, since s/t>1 then ensures that the larger negative-root contribution dominates the odd difference at every later odd n. We have g_1=C−K+2L>0,
  g_2=C(C−K−L−1)+2K−L(L+1),
and the recurrence gives
  g_3−C²g_1=−C²(3L+1)+2CK+(C+L)g_1−K(L+1)<0
using K<=C, L<=C, g_1<=3C, L>=5. For b>=4, g_2>0 (direct b=4,5; b>=6 use C>=8b² and C−K=2C/(b+1)); hence all even n>=2 positive and all odd n positive. At b=3, g_2=−30, g_4=825>0, g_1=15, g_3=195; all even n>=4 positive, and all odd n positive by convergence to the same a>0.

For odd r>=7, r−2 odd, one of the two gaps is odd and one even. A zero gap has negative g; the b=3 gap 2 is likewise negative. For all positive products, decreasing the odd gap increases its normalized factor and increasing the even gap increases its factor. Thus the unique optimal unordered pair is {1,r−3}. For r=5 this is immediate by the same monotonicity except b=3, where direct products −450>−1170 suffice. For r=3 only {0,1} exists. In particular the odd runner-up has exactly 2r named central words.

## Strengthened small-radix bank replay

Use generic run(b,L,input,W) from the prior small-radix certificate (72c7e53e4353ebb9cda86997026f1672f127a101), replacing its W=64b² by the specified W and extending the range automatically by a neighbor. For b=6 start at L=2 with range [-1,2b²+b−1]; for b=3,4,5 start at L=3 over the full extended label interval used there.
```js
// Same exact run as that paper with a W parameter and L=2 range when b=6:
for(let [b,W,L,nf,nnext] of [[3,48n,3,24,66],[4,16n,3,12,48],[5,96n,3,0,0],[6,512n,2,4,30]]){
 let a=run(b,L,null,W);if(a.fail.length!==nf)throw Error("first");
 if(nf){
  let ext=[...new Set(a.fail.flatMap(D=>Array.from({length:2*b+2},(_,i)=>D+b**L*(i-1))))];
  let e=run(b,L+1,ext,W);if(e.count!==nnext||e.fail.length)throw Error("second");
 }
}
```
These searches were executed and the chosen convex comparisons were directly replayed entrywise. For the short cases r=3 (b=3,4), r=4 (b=3), direct exact residue convolution gives runner-up residue sets from exactly the two-extra-defect central words; in fact I checked all b=3,...,8 and r=3,...,6. The bound check for b=4,...,8 is:
```js
for(let [b,W] of [[4,16],[5,96],[6,512],[7,3136],[8,4096]]){
 let C=1n;for(let j=1;j<=b;j++)C=C*BigInt(2*b-j)/BigInt(j);
 let B=BigInt(b),L=2n*B-1n;
 let n=2n*(2n*(C-L)**2n+(B+1n)*(C*C-(C-L)**2n)),d=C*(B+1n)*(C-L)**2n;
 if(n*BigInt(W+1)>=d)throw Error("bound");
}
```

The next structural target is a closed analytic maximizer for the even three-defect gap score (finite tests suggest {1,1,r−5} for even r>=6, but that is not asserted here). The reusable exact transfer is the rank-one mixed-trace correction, coupled with phase-seam local dominance that is quantitative enough to separate whole structural strata. The second-largest fiber theorem is again a repunit convolution result, not a claim about digits of pi.
