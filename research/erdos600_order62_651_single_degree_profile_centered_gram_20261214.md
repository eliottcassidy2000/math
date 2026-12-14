# A 651-edge cap-one graph at order 62 has only one possible degree profile

The [unrestricted upper bound F₁(62)≤651](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) leaves one edge count above the 648-edge cap-two witness. Here a 651-edge graph is forced to have **five degree-18, twenty-one degree-20, and thirty-six degree-22 vertices**. This does not rule out that profile or close the same-order comparison.

## Charge reduction

Use x_v=d(v)/2−10, D=31, T=217 and C=27, with halfdegrees r_v. Let H be the positive-charge set of size h, P its total charge and L=P−D. The neighborhood triangle count gives
$$
 \delta_v=C-19x_v-\sum_{u\sim v}x_u\ge0,
 \qquad \sum_v\delta_v=T+2\left(124-\sum_v x_v^2\right).
$$
The first is the missed-page count at a vertex; the second follows because each triangle has degree sum at most 64. Removing one vertex and all its incident pages leaves a cap-one graph on 61 vertices with at most 630 edges, giving x_v≥−3. The local inequality gives x_v≤6 by comparing the neighbor sum with −3(20+2x_v).

No triangle has three highs. If k_v counts the pages through a high vertex v having no other high, and a_v is its negative-neighbor charge, the [high-incidence argument](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) implies
$$
 k_v+a_v\ge20x_v-17,\quad \sum k_v\le K=2T-10h-P,\quad
 7h-3P\ge18D-2T=124.
$$
The bound k_v≤10+x_v also gives L≥19x_v−27 for each high vertex. The exact histogram enumeration below uses these conditions, the total square budget and the low-vertex missed-page bound obtained by giving each vertex its largest available neighbor charges (also constrained by its paired link). It leaves 41 possible charge histograms, all with positive charge exactly one and 0≤L≤8. The [previous weighted Gram bound](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md) excludes L≤3. Its cubic with the shift optimized to 5.2 also excludes L=4.

## Keep pairwise degree variation in the centered trace

Let J be the adjacency on H, d=J1, s=Σd_i, t=Σd_i², and w=dᵀJd. All high degrees in the full graph are 22, so d_i≤11. Its missed-page matrix M has zero on the diagonal and on edges of J, and row sums at most 2δ_i. The centered Gram argument of the 651 upper-bound proof gives
$$
 0\ge 12\operatorname{tr}\bigl(X^\top(J-I)X\bigr)+\operatorname{tr}(X^\top M X),
 \qquad X=(I-11^\top/h)(6I+J).
$$
The trace formula in that proof applies with the actual t. The cubic read w is not bounded by 121s alone: the exact identity is
$$
 w=\sum_i d_i^3-\sum_{uv\in E(J)}(d_u-d_v)^2 .
$$
For each degree class j, compute a per-vertex lower bound on the squared cost by taking its j closest available other degrees. The sum in that class counts any positive-cost edge at most once. Summing across all classes counts each positive-cost edge twice. The larger of the best class bound and half the total is therefore a valid subtraction from Σd_i³.

Because M is supported only on nonedges, the uncentered inner product of rows i and j of 6I+J is nonnegative (no term from the diagonal shift). After centering,
$$
 \langle X_i,X_j\rangle
 \ge -\frac{72+23(d_i+d_j)}h+\frac{(6+s/h)^2}h
 \quad\text{on the support of }M .
$$
This uses (Jd)_i≤11d_i and the square mean bound on the norm of the row mean. With
$$
 u_i=\max\bigl(0,h^2(72+46d_i)-(6h+s)^2\bigr),
$$
the M term is at least −2Σ_i u_i δ_i/h³. Crucially the large row penalties need not be assigned to low induced degrees. Since δ_i=8−d_i+w_i with 0≤w_i≤L, first charge the forced amount max(0,8−d_i) at each vertex, then allocate remaining slack greedily to the largest u_i up to those per-vertex capacities. Total slack is at most 8h−s+18L. Enumerate induced degree histograms with even 2(11h−217)≤s≤11h. The exact smallest scaled lower bounds for h=37,38,39 (L=6,7,8) are 10,037,776; 127,426,368; and 268,409,584, respectively, all strictly positive. Thus these three values of L are impossible.

## L=5 leaves only degree-18 negatives

Use the cubic for the weighted matrix C*=J+M/10, with shift 5.3. For a charge −a neighbor type use Perron weight a/(λ+9−a). The same row proof gives the Perron bound provided
$$
\lambda\ge8+\sum_a\frac{a(10-a)n_a}{\lambda+9-a},
$$
where n_a counts vertices of charge −a. Indeed common high neighbors with a nonadjacent negative vertex are at most 10−a, and with an adjacent negative vertex at most one. Each correction is therefore absorbed by its own denominator, while the missed-page term can be absorbed as in the source proof. For L=5 and any type −2 or −3, the four charge distributions and rational λ values in the code below give a strict cubic contradiction. The remaining possibility at L=5 is five vertices of degree 18. This proves the stated unique necessary profile, not realizability.

```javascript
function profiles(e){
 const C=e/3-190,D=e-620,T=e/3,Q=(64*T-12400-40*D)/2, n=62;
 const lo=Math.ceil((e-630)/3)-10,hi=Math.floor((C-20*lo)/(19+2*lo));
 let arr=Array(hi-lo+1).fill(0),res=[],seen=0;
 function check(){
  seen++;
  let got=0,h=0,P=0,L=0,negcap=0;
  for(let x=lo;x<=hi;x++){
   const s=arr[x-lo];if(!s)continue;
   if(x>0){h+=s;P+=x*s;}
   if(x<0){L-=s*x;negcap-=x*s*(20+2*x);}
   let d=20+2*x,S=0;
   for(let y=hi;y>=lo;y--){
    let k=Math.min(d,arr[y-lo]-(x===y?1:0));S+=k*y;d-=k;if(!d)break;
   }
   S=Math.min(S,(10+x)*(2-x));
   if(S<-(20+2*x)*(-lo))return;
   got+=s*Math.max(0,C-19*x-S);
  }
  if(19*P-C*h+2*Math.max(0,10*h+P-T)>negcap)return;
  const sq=arr.reduce((s,t,i)=>s+t*(i+lo)**2,0);if(got>T+2*(Q-sq))return;
  res.push({arr:arr.slice(),got,Q:sq});
 }
 function go(x,n,s,q){
  if(x===hi){if(s===n*x&&q>=n*x*x){arr[x-lo]=n;check();}return;}
  for(let k=0;k<=n&&k*x*x<=q;k++){
   if(s-k*x<(n-k)*(x+1)||s-k*x>(n-k)*hi)continue;
   const r=q-k*x*x,b=s-k*x;if(b*b>r*(n-k))continue;
   arr[x-lo]=k;go(x+1,n-k,b,r);
  }
 }
 go(lo,n,D,Q);
 return {e,lo,hi,total:seen,n:res.length,patterns:res};
}

function check(e,h,r){
 const T=e/3,b=T-209,L=h-(e-620),C=Array(12).fill(0);let ans=Infinity,witness=null,count=0;
 for(let s=2*(11*h-T);s<=11*h;s+=2){
  const E=b*h-s+18*L;if(E<0)continue;
  const gap=11*h-s;
  function go(d,n,g,need){
   if(d===12||g<0||need>E)return;
   if(d===11){if(g)return;C[11]=n;count++;
    let t=0,w=0,dseq=[];
    for(let d=0;d<=11;d++){t+=C[d]*d*d;w+=C[d]*d*d*d;}
    let diff=0,sd=0;
    for(let d=1;d<=11;d++)if(C[d]){
     let need=d,r=0;
     for(let x=0;x<=11&&need;x++){
      for(let k of x?[d-x,d+x]:[d])if(k>=0&&k<=11){let l=Math.min(need,C[k]-(d===k?1:0));r+=l*x*x;need-=l;}
     }
     diff=Math.max(diff,C[d]*r);sd+=C[d]*r;
    }
    w-=Math.max(2*diff,sd)/2;
    let tr2=2*h*h*(-r*r*h+(2*r-1)*s)-2*h*(2*r*r*(s-h)+4*r*(t-s)+2*w-2*t)+2*(s-h)*(r*r*h+2*r*s+t);
    let cost=0,slack=E-need;
    for(let d=11;d>=0;d--){
     let u=Math.max(0,h*h*(2*r*r+2*(2*r+11)*d)-(r*h+s)**2);
     let take=Math.min(slack,C[d]*Math.max(0,b+L-Math.max(b,d)));
     cost+=2*u*(C[d]*Math.max(0,b-d)+take);slack-=take;
    }
    let q=6*tr2*h-cost;
    if(q<ans){ans=q;witness=[s,C.slice(),E,need,tr2,cost];}
    return;
   }
   for(let k=0;k<=n&&k*(11-d)<=g;k++){
    if((n-k)*(10-d)<g-k*(11-d))continue;
    C[d]=k;go(d+1,n-k,g-k*(11-d),need+k*Math.max(0,b-d));
   }
  }
  go(0,h,gap,0);
 }
 return {e,h,r,ans,witness,count};
}
const cand=profiles(651).patterns.filter(({arr:a})=>{
 let P=a.reduce((s,n,i)=>i>3?s+n*(i-3):s,0),h=a.slice(4).reduce((x,y)=>x+y,0),L=P-31,K=434-10*h-P;
 return 7*h-3*P>=124&&K>=0&&a.every((v,i)=>i<=4||!v||(L>=19*(i-3)-27&&K+L>=20*(i-3)-17));
});
if(cand.length!==41||cand.some(({arr:a})=>a.slice(5).some(Boolean)||3*a[0]+2*a[1]+a[2]>8))throw Error("charge reduction");
for(const h of [37,38,39])if(check(651,h,6).ans<=0)throw Error("centered Gram");
for(const [a,d,z,x,k] of [[4,0,0,10000,5200],[3,1,0,10389,5300],[1,2,0,10337,5300],[2,0,1,10276,5300],[0,1,1,10224,5300]]){
 const X=BigInt(x), R=BigInt(k), H=31n+BigInt(a+2*d+3*z), s=2n*(11n*H-217n);
 if((X-8000n)*(X+8000n)*(X+7000n)*(X+6000n)<
   1000000n*(BigInt(9*a)*(X+7000n)*(X+6000n)+BigInt(16*d)*(X+8000n)*(X+6000n)+BigInt(21*z)*(X+8000n)*(X+7000n)))throw Error("Perron");
 if(1000000n*(1100n-2n*R)*s+1100n*R*R*H+(X-1100n)*(X+R)**2n>=0n)throw Error("polynomial");
}
```
