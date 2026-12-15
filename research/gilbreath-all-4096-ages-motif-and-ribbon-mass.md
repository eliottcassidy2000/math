# All 4096 ages: motif certificate fills every terminal residue

The [two-motif column test](https://github.com/eliottcassidy2000/math/blob/72f0fb22059d56551a36ccf16f7c949537298994/research/gilbreath-mixed-collar-every-residue-two-motif-certificate.md) and the [full-rank Steinhaus ribbons](https://github.com/eliottcassidy2000/math/blob/46aed45bffaccefa6c69c2fd199d5ec5274586c7/research/gilbreath-collar-rank-steinhaus-basis-mass-ten-ninths.md) measure distinct directions: presence anywhere in a named residue, and independence inside the two compulsory triangles. They can be added without counting any cell twice.

I ran the motif test for **every** age 0 through 4095 at width P=4096, not just the dyadic ages. Every residue of every age showed both 11 and 101, using raw half-gap indices strictly below 498833. The last receipt was age 1299. By the cited single-column lemma, in a hypothetical first-failure collar of depth d≥498833 each corrected terminal row has at least one odd entry in every residue mod P, with no clipping. In particular every such corrected row has P occupied residues, including every age that wraps across a block. This does not assert that any particular row has full rank outside the compulsory ribbon.

For d also above the anchored full-rank cutoff, put K=1+(s mod P), C=P−K. The two rank ribbons consist of K(K+1)/2 and C(C+1)/2 row/residue slots. Charge their masses B(K), B(C) exactly as in the ribbon result. Charge one odd cell for each of the remaining P²−K(K+1)/2−C(C+1)/2 slots. Different row/residue slots contain disjoint cells. Undoing the final correction can subtract at most εP (ε=h mod 2). This proves the lower bound on actual, **unclipped** terminal mass:
```
 B(K)+B(C)+P²−K(K+1)/2−C(C+1)/2−εP.
```
The leading term is (7/4)P²+O(P). The exact minima at P=4096, with the published B, are **29,315,098** for even final height and **29,311,002** for odd final height (K=2047 and K=2049 tie). The rank prerequisite is unchanged. The previous clipped 18.6 million result used a smaller set of cells, so the two numerical bounds are not on identical domains. These are necessary conditions, not a verification of the wall or a proof of Gilbreath.

## Reproducible certificate

```js
const P=4096,N=129*P,cap=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
const C=new Uint8Array(cap+1),b=new Uint8Array(N);
for(let p=3;p*p<=cap;p+=2)if(!C[p])for(let j=p*p;j<=cap;j+=2*p)C[j]=1;
let last=3,k=0;
for(let p=5;k<N&&p<=cap;p+=2)if(!C[p]){b[k++]=((p-last)/2)&1;last=p;}
if(k!==N||last!==7819417)throw Error("prime receipt");
let best=[0,0];
for(let e=0;e<P;e++){
 const flags=new Uint8Array(P);let left=P,receipt=0;
 for(let j=3*P;j<N-e;j++){
  if(!b[j])continue;
  const u=j&(P-1);if(flags[u]===3)continue;
  if(b[j-P])flags[u]|=1;else if(b[j-2*P])flags[u]|=2;
  if(flags[u]===3&&!--left){receipt=j+e+1;break;}
 }
 if(left)throw [e,left];
 if(receipt>best[0])best=[receipt,e];
 for(let j=0;j<N-e-1;j++)b[j]^=b[j+1];
}
if(best[0]!==498833||best[1]!==1299)throw best;
function B(w){const n=w-w%2;return n<12?w*w:Math.max(w*w,2*n*n-13*n/2+3);}
for(const eps of [0,1]){
 let best=Infinity,where=[];
 for(let K=1;K<=P;K++){
  const C=P-K,z=B(K)+B(C)+P*P-(K*(K+1)+C*(C+1))/2-eps*P;
  if(z<best){best=z;where=[];}if(z===best)where.push(K);
 }
 console.log(eps,best,where);
}
```
