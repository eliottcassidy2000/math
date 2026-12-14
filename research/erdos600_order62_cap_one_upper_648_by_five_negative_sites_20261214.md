# The unrestricted cap-one upper bound at order 62 is at most 648

The [651-edge cap-one profile reduction](https://github.com/eliottcassidy2000/math/blob/8f03be27050c40855ecb38be5d3d755cdf995c03/research/erdos600_order62_651_single_degree_profile_centered_gram_20261214.md) leaves exactly five vertices of degree 18, 21 of degree 20, and 36 of degree 22 in a hypothetical 651-edge graph. **That profile is impossible.** Therefore F₁(62)≤648. The existing cap-two witness has 648 edges, so this proves a non-strict comparison at order 62; a 649-edge cap-two witness would now suffice, or an exclusion of the remaining 648-edge cap-one case. It is not a resolution of Erdős #600.

## The new mark: an induced degree eleven spends a negative site

Let J be the induced graph on the 36 high vertices of degree 22, with induced degrees d_i and degree sum s. Keep H₁₁={v∈J:d_v=11}, of size x. The missed-page relation gives δ_v=8−d_v+w_v≥0, where w_v counts the negative neighbors of v among the five degree-18 vertices. Thus every member of H₁₁ has at least three of those five neighbors. Any two of them share a negative neighbor. **When they are adjacent, their unique triangle page is therefore negative**. The five negative sites have only 5·9=45 triangle incidences in total. Consequently
```
e(J[H₁₁])≤45,
s/2 ≤ s−11x+45,
e_J(H₁₁,J\H₁₁) ≥ max(0,11x−90).
```
The middle inequality uses that the total degree outside H₁₁ upper-bounds the number of edges having an endpoint there. The final inequality strengthens the subtraction from the cubic degree moment: each of those edges has a squared endpoint-degree difference of at least one. This addresses exactly the previously surviving obstruction, which relied on packing too many induced-degree-eleven vertices.

## Exact centered Gram check

Use the [centered Gram inequality](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) with X=(I−11ᵀ/h)(6I+J), where 1 denotes the vector of ones and h=36. It is
```
0 ≥ 12 tr[Xᵀ(J−I)X] + tr[Xᵀ M X],
```
where M has nonnegative entries supported on nonedges, with row sums at most 2δ_i. Here 358≤s≤396, s is even, and the total missed-page slack is at most 8h−s+18·5. The previous exact degree-histogram evaluator expands the main trace using t=Σd_i² and w=dᵀJd=Σd_i³−Σ_(uv edge)(d_u−d_v)². Its two former lower bounds for the last sum come from the aggregate cheapest degree differences (divide the total by two) and the largest contribution of one degree class. Add the independent lower bound max(0,11x−90), and take the maximum of all three bounds to avoid double counting. For the M term reserve each vertex's forced slack max(0,8−d_i), then allocate any remaining total slack by largest nonnegative row penalty using δ_i≤13−d_i. This is an overestimate of the magnitude of the negative correction and is valid for every actual J.

The following is the standalone final check; the preceding charge-profile reduction is cited above rather than assumed to hold at 648 edges. It tests precisely 9,692 induced-degree histograms after the two new bounds are applied. Its least scaled lower bound (scale h³) is **14,234,144**, strictly positive, contradicting the Gram inequality. All arithmetic in the replay is exact at shift 6, including the intermediate doubled traces.

```js
function check(e,h,r){
 const T=e/3,b=T-209,L=h-(e-620),C=Array(12).fill(0);let ans=Infinity,witness=null,count=0;
 for(let s=2*(11*h-T);s<=11*h;s+=2){
  const E=b*h-s+18*L;if(E<0)continue;
  const gap=11*h-s;
  function go(d,n,g,need){
   if(d===12||g<0||need>E)return;
   if(d===11){if(g||s-11*n+45<s/2)return;C[11]=n;count++;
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
    w-=Math.max(2*diff,sd,2*Math.max(0,11*C[11]-90))/2;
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

const out=check(651,36,6);
if(out.ans!==14234144||out.count!==9692)throw Error(JSON.stringify(out));
```

The certified disappearance of the 651 profile tightens the actual unrestricted comparison, not only a selected lift family. It also shows what the marked charge adds: **the rarest maximum induced degree is controlled by the five real page vertices**, whereas a generic trace bound can assign those high–high edges freely.
