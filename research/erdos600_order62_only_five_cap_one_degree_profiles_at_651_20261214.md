# Erdős #600 at order 62: only five degree profiles remain at 651

The [unrestricted upper bound 651](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) and the [explicit cap-two lower bound 648](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md) leave a narrow question at order 62. Every hypothetical 651-edge cap-one graph must have all degrees at most 22, with exactly 36 or 37 vertices of degree 22. More precisely, writing x_v=d(v)/2−10, only the following multisets of absolute negative charges survive the tests here:

| Number of degree-22 vertices | Absolute negative charges |
|---:|---|
| 36 | (1,1,1,1,1), (1,1,1,2) |
| 37 | (1,1,1,1,1,1), (1,1,1,1,2), (1,1,1,3) |

All other vertices have degree 20. This is a necessary condition, not a realization of any remaining profile or an improvement of the numeric upper bound. It extends the [first weighted-Gram certificate](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md): the same quadratic observable becomes sharper when it retains the individual negative charges rather than just their sum.

## Collapse of the high charges

There are T=217 triangles, D=Σx_v=31, and at most two high vertices in a triangle. Let H be the positive set, h its size, P the sum of positive charges and L=P−31. For a high vertex let k_v count its pages on which it is the only high vertex and w_v the sum of absolute negative charges among its neighbors. The neighborhood constraint and the high-incidence count, as in the [651 upper bound](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md), give
```
7h−3P ≥124,    10h+P ≤434,
k_v+w_v ≥20x_v−17,    Σ_H k_v ≤434−10h−P.
```
With P≥h these give 31≤h≤39; the two upper bounds on P give P≤47, hence L≤16. Since k_v≤10+x_v and w_v≤L, x_v≥3 is impossible. If x_v=2 then w_v≥11, so P≥42 and h≥36. Now exactly P−h vertices have charge two; together they require at least (P−h)(54−P) sole-high pages, which exceeds 434−10h−P for every allowed integral pair (h,P) with P≥42. Hence every high charge is one and h=31+L.

## Two complementary refinements

Let J be the induced high adjacency, d_i its degrees, s=Σ d_i, and M the missed-page matrix. The corrected C=J+M/10 has λ₂≤11/10, nonnegative entries, tr C=0, tr C³≥0, and tr C²≥s≥22h−434; these follow from the same neighborhood Gram calculation. For a high vertex with negative-neighbor charge sum w and high degree d, put δ=8−d+w. Then d≤min(11,8+w), and row sum M≤2δ.

For h=35,36,37 we strengthen the Perron step. List the absolute charges as A=(a₁,…). If a high vertex touches the negative subset I, let w=Σ_I a_i. The sum of the charges w_u of its d high neighbors is at most
```
min(dL, d(L−w)+w, w + Σ_(i outside I) a_i(10−a_i)).
```
The second bound follows because any negative neighbor of v touches at most one high neighbor of v (one common neighbor of adjacent vertices). The third also counts nonadjacent negative vertices, for which there are at most 10−a_i common neighbors, one per page. This upper bound can be maximized over subsets I of a given sum w.

Choose a positive, nondecreasing, discretely concave weight F(w). For fixed d and an upper bound S on Σ w_u, the maximum of ΣF(w_u) is bounded by taking the d arguments as equal as possible at total S. The additional M/10 contributes at most δ F(L)/5 to that row. Thus the exact finite test below bounds the Perron eigenvalue q by 10, 10.39 or 10.71 respectively for the listed profiles. At L=4 the test uses the weaker generic 9L−8w instead, so covers every partition of four. The cubic (11/10−x)(x+a)^2, with a=5.20, 5.35, or 5.51 respectively, then gives a negative upper bound on its trace over the nonprincipal eigenvalues, impossible because each summand is nonnegative. Earlier work already excludes h≤34.

For h=38,39, strengthen the centered-square step rather than the Perron step. Set X=Π(6I+J), with Π centering. The uncorrected lower bound
```
tr Xᵀ(J²+10J−11I)X ≥12 tr Xᵀ(J−I)X
```
uses the positive square (J−I)². The [earlier trace expansion](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md#3-three-checks-all-exact) bounds the right side using d_i≤11 and triangle-free J. Instead of using a norm bound on two arbitrary rows of X, use the fact (6I+J)² is entrywise nonnegative and its row sums are at most 17². Centering on both sides therefore gives each entry of XXᵀ at least −578/h (the grand-average term is positive). Since ΣM≤2Σδ and Σδ≤26h−558−s, the resulting lower bound on the full corrected trace is positive at h=38,39. That contradicts the centered Gram inequality. The finite proof uses the same retained error matrix, but discounts only what the row centering can actually remove.

## Exact arithmetic replay

```js
for(let h=31;h<=62;h++)for(let P=Math.max(42,h);P<=62;P++){
 if(7*h-3*P<124||10*h+P>434)continue;
 if((P-h)*(54-P)<=434-10*h-P)throw Error("high-charge collapse");
}
const cases=[[[1,1,3],[1000,1061,1122,1183,1244,1305],1039],[[1,2,2],[20000,22170,23800,24890,25440,25450],1039],[[1,4],[20000,21080,22160,23240,24320,25400],1039],[[2,3],[20000,21285,22540,23765,24960,26125],1039],[[5],[20000,21060,22120,23180,24240,25300],1039],[[1,1,2,2],[1000,1120,1205,1288,1290,1290,1290],1071],[[1,2,3],[1000,1120,1205,1288,1290,1290,1290],1071],[[1,1,4],[20000,21055,22100,23135,24160,25175,26180],1071],[[1,5],[20000,20980,21960,22940,23920,24900,25880],1071],[[2,2,2],[20000,20785,21540,22265,22960,23625,24260],1071],[[2,4],[20000,20975,21940,22895,23840,24775,25700],1071],[[3,3],[20000,21250,22480,23690,24880,26050,27200],1071],[[6],[20000,21040,22080,23120,24160,25200,26240],1071]];
cases.push([[1,1,1,1],[10000,10605,11180,11725,12240],1000]);
for(const [A,F,q] of cases){
 const L=A.reduce((x,y)=>x+y),h=31+L,U={};
 if(F.some((f,i)=>i&&(f<F[i-1]||i>1&&f+F[i-2]>2*F[i-1])))throw Error("concavity");
 if(L===4){for(let w=0;w<=4;w++)U[w]=36-8*w;}
 else for(let i=0;i<1<<A.length;i++){
  let w=0,k=0;for(let j=0;j<A.length;j++)if(i>>j&1){w+=A[j];k+=A[j];}else k+=A[j]*(10-A[j]);
  U[w]=Math.max(U[w]??0,k);
 }
 for(const ww in U){
  const w=Number(ww);
  for(let d=0;d<=Math.min(11,8+w);d++){
   const S=Math.min(d*L,U[w],d*(L-w)+w),x=d?Math.floor(S/d):0,r=d?S%d:0;
   const N=5*((d-r)*F[x]+r*(F[x+1]??0))+(8+w-d)*F[L];
   if(100*N>5*q*F[w])throw Error("Perron");
  }
 }
 const a=({4:520,5:535,6:551})[L],s=22*h-434;
 const certificate=10000*(110-2*a)*s+110*a*a*h+(q-110)*(q+a)**2;
 if(certificate>=0)throw Error("cubic sign");
}
for(const h of [38,39])for(let s=22*h-434;s<=Math.min(11*h,26*h-558);s+=2){
 const num=h*h*(-36*h+11*s)-2*h*(36*(s-h)+12*(11*s-s)+121*s-11*s)+(s-h)*(36*h+23*s);
 if(12*num-1156*(26*h-558-s)*h<=0)throw Error("centered sign");
}
```
