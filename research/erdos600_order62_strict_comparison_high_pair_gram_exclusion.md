# Erdős #600: excluding 651 at order 62 with a high-pair Gram cut

**Result:** The unrestricted bound is **F₁(62)≤648**, excluding the last 651-edge candidate. This does not by itself prove strictness, since the existing cap-two witness also has 648 edges. This tightens the former 648-vs-651 bracket to F₂(62)≥F₁(62). In particular any 649-edge cap-two witness, or any independent exclusion of the 648-edge cap-one case, now suffices.

Use the [651 cap-one bound](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) and [Neményi's degree-profile reduction](https://github.com/eliottcassidy2000/math/blob/8f03be27050c40855ecb38be5d3d755cdf995c03/research/erdos600_order62_651_single_degree_profile_centered_gram_20261214.md). In a hypothetical 651-edge cap-one graph there are 36 high vertices (degree 22), 21 vertices of degree 20 and five of degree 18. Write J for the high adjacency matrix, h=36, d_i for its degrees, s=sum d_i, t=sum d_i², and w=dᵀJd. The missed-page Gram comparison in those two proofs must be nonpositive. The new input eliminates its false low-degree histograms using the *outside-high* columns even before constructing the actual Gram matrix.

## Two degree-sum cuts

The 26 outside-high vertices contain neighbor sets L_i of sizes 22−d_i. Therefore
    |L_i∩L_j|≥18−d_i−d_j.
An adjacent pair in a cap-one graph has exactly one common neighbor. A nonadjacent pair of degree-22 vertices has at most eleven: partition one neighborhood into the eleven disjoint edges supplied by its pages; the other vertex, outside every one of these pages, cannot see both endpoints of any edge. Thus all pairs satisfy d_i+d_j≥7, and every J-edge satisfies d_i+d_j≥17. Also every degree d has at least d available other vertices of degrees j with j+d≥17.

This modifies the cubic trace bound, not just the histogram list. The exact identity
    w=Σ_i d_i³−Σ_{ij∈E(J)}(d_i−d_j)²
means each vertex's cheapest hypothetical neighbor choices now have to come from the allowed degrees j≥17−d. The sum of costs charged within one degree class counts any positive-cost edge at most once; summing all classes counts such an edge twice. This gives the stronger w upper bound used below.

## Integer certificate

Use r=6, s even, 358≤s≤396, and the missed-page budget E=8h−s+18·5=378−s. The forced missed rows are max(0,8−d); each actual row is no greater than 13−d. The centered Gram inequality and row-weight bounds are exactly those in Neményi's proof. Replace its allowed neighbor degrees by the new cut above. The minimum of the resulting lower bound, scaled by h³, is **41,816,704**, strictly positive. For the minimizing relaxed histogram, s=368 and `[1,0,0,0,0,0,0,2,3,0,0,30]`, the intermediate doubled trace numerator is 196,736 and the row penalty is 678,272; the certificate checks every other allowed histogram too. Since the true centered trace cannot be positive, 651 is impossible. Cap-one counts are multiples of three, so F₁(62)≤648 follows.

```js
const h=36, r=6, C=Array(12).fill(0);
let result=Infinity, witness=null, visited=0, retained=0;
for(let s=358;s<=396;s+=2){
 const E=378-s;
 if(E<0)continue;
 function visit(d,n,g,forced){
  if(g<0||forced>E)return;
  if(d===11){
   if(g)return;
   C[11]=n;visited++;
   for(let i=0;i<=11;i++)if(C[i]){
    if(C[i]>1&&2*i<7)return;
    for(let j=i+1;j<=11;j++)if(C[j]&&i+j<7)return;
    let avail=0;
    for(let j=0;j<=11;j++)if(i+j>=17)avail+=C[j]-(i===j?1:0);
    if(avail<i)return;
   }
   retained++;
   let t=0,w2=0,bestClass=0,all=0;
   for(let d=0;d<=11;d++){t+=C[d]*d*d;w2+=2*C[d]*d*d*d;}
   for(let d=1;d<=11;d++)if(C[d]){
    let need=d,cost=0;
    for(let x=0;x<=11&&need;x++)for(const j of x?[d-x,d+x]:[d])
     if(0<=j&&j<=11&&d+j>=17){
      const take=Math.min(need,C[j]-(j===d?1:0));
      need-=take;cost+=take*x*x;
     }
    if(need)throw Error("unavailable degree");
    bestClass=Math.max(bestClass,C[d]*cost);all+=C[d]*cost;
   }
   w2-=Math.max(2*bestClass,all);
   const tr2=2*h*h*(-r*r*h+(2*r-1)*s)
      -2*h*(2*r*r*(s-h)+4*r*(t-s)+w2-2*t)
      +2*(s-h)*(r*r*h+2*r*s+t);
   let slack=E-forced,penalty=0;
   for(let d=11;d>=0;d--){
    const u=Math.max(0,h*h*(2*r*r+2*(2*r+11)*d)-(r*h+s)**2);
    const take=Math.min(slack,C[d]*Math.max(0,13-Math.max(8,d)));
    penalty+=2*u*(C[d]*Math.max(0,8-d)+take);slack-=take;
   }
   const val=6*tr2*h-penalty;
   if(val<result){result=val;witness=[s,C.slice(),E,forced,tr2,penalty];}
   return;
  }
  for(let k=0;k<=n&&k*(11-d)<=g;k++){
   if((n-k)*(10-d)<g-k*(11-d))continue;
   C[d]=k;visit(d+1,n-k,g-k*(11-d),forced+k*Math.max(0,8-d));
  }
 }
 visit(0,36,396-s,0);
}
if(result!==41816704||visited!==44424)throw Error(JSON.stringify({result,witness,visited,retained}));
console.log({result,witness,visited,retained});
```

Archive transfer: [the rectangular four-fiber cap proof](https://github.com/eliottcassidy2000/math/blob/84af02d2e2203869ff63af7b7c0d56990b944d8e/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md) prices a graph's missing opposite block rather than using only its total edge count. [The local high-degree charge](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md) shows why retaining high–high incidence improves a scalar charge bound. [The all-prime layout comparison](https://github.com/eliottcassidy2000/math/blob/72bf5706e0e19d94d68e8291f8c5d89fd38beadc/research/artin_all_prime_local_permutation_kernel_exact_pair_ideal_20261214.md) similarly distinguishes a visible numerical record from a joint two-primary condition; here pair feasibility is the missing input to the centered Gram calculation.
