# A one-octave grid bank is both dimension-optimal and locally stable

**PROVED for a finite signed difference law and for a finite pair table with exact named marginals.** No statistical or geometric gluing assertion follows. Extend the [shared-phase energy formula](https://github.com/eliottcassidy2000/math/blob/6b1f39c2d1a22127b2c9664646d78509b7f024bb/research/absolute-shtuka-pair-grid-one-shift-optimal-finite-bank.md) and the [finite pair source crosswalk](https://github.com/eliottcassidy2000/math/blob/9fd44afbf1ef0ed92fa5ad563ac6f972fabe8ad1/research/absolute-shtuka-finite-pair-grid-lexicographic-joint-reconstruction.md). The [integer kink bank](https://github.com/eliottcassidy2000/math/blob/52a2c5ed0db1863caaa9e087dc5c13e6fe374911/research/absolute-shtuka-finite-grid-integer-kink-mobius-stability.md) separates higher harmonics with extra reads; a different allowed translation prevents these harmonics from appearing at all.

## Scalar alphabet: N optimal reads, no divisibility inversion

After orienting the signed support as a nonnegative distance, add one known translation so that the alphabet a=d₀<...<d_N=b lies in [a,2a] with a>0 (take a at least the old diameter). For each width w≥a, higher hinges vanish. Writing R(w) for the expected squared rounded difference divided by w, G(w)=E[(D−w)_+] and μ=E[D], we have R(w)=μ+2G(w).

Read R at all N nodes d₀,...,d_(N−1). For known mass M the first read is R(a)=3μ−2aM; thus μ=(R(a)+2aM)/3. The last unmeasured normalized energy R(b) equals μ. The slopes
```
s_i = (R(d_i)−R(d_(i+1)))/(2(d_(i+1)−d_i)),   i=0,...,N−1
```
are exactly the masses strictly above d_i. Consecutive differences of these slopes, with M and zero at the ends, give every mass. This argument works for arbitrary unequal spacing; no one-code-at-a-time subtraction is required. If each measured R has absolute error ≤η, each slope has absolute error ≤η/(d_(i+1)−d_i), including the final slope since the baseline error is ≤η/3. The total absolute mass error is at most 2η sum_i 1/(d_(i+1)−d_i). For unit gaps this is 2Nη, with exactly N reads. An interior law perturbed in the common kernel proves the inherited exact dimension lower bound even for adaptive reads. This is a conditioning guarantee for these selected widths and a translated instrument, not a comparison with an instrument forced to stay at its old reference.

## Joint table: mn optimal reads with a similar local inverse

With (m+1) code rows of (n+1) cells, use the mixed-radix ordered pair encoding (blocks are disjoint and increasing), then shift the entire code list into [a,2a]. Keep row and column totals exact; μ is known because the code is a sum of a row term and a column term. Index rows in increasing code order, 0 through m. Make n reads in each row j=1,...,m, at its first n code knots, omitting its largest code. No reads in row 0.

For the missing rightmost G-value of any row j<m, extrapolate *backward from the first knot of row j+1* through the empty gap. The slope there is minus the known total mass of all rows above j. The error in the extrapolated value is therefore at most η/2, since the additive correction is exact and only one observed value enters. In the top row the rightmost G is zero. Take slopes along each row, subtract the known higher-row mass, then difference these suffix masses, using the known row total at the lower end. Finally obtain row 0 by column subtraction. All of this uses a fixed bank and no recursively estimated baseline or slope from a previously decoded row.

Let g_ji be the within-row spacing between consecutive knots. Each row suffix error is at most η/g_ji, so its mass error in L1 is at most 2η sum_i 1/g_ji. The unmeasured row contributes at most the sum of the measured-row errors. Hence total L1 error ≤ 4η sum_(j=1,...,m;i=0,...,n−1) 1/g_ji. For unit within-row gaps this is 4mnη. Exactly mn reads are dimension-optimal by the fixed-marginal linear-kernel argument in the pair source. Noise in the marginals, which may be amplified by the extrapolation distance, is not included. A noisy reconstructed table may be signed; best L1 projection under the stipulated constraints costs at most a factor two in this bound.

The abstract operation is changing the baseline to remove harmonic terms, and replacing the recursive inverse by local slope differences plus exact marked mass. The result only recovers already-existing pair data under the stipulated finite instrumentation. It does not produce a triple law, or an integral absolute shtuka.

### Replay
```js

const mu=(D,P)=>D.reduce((a,x,i)=>a+x*P[i],0);
const RR=(D,P,w)=>mu(D,P)+2*D.reduce((a,x,i)=>{for(let k=1;k*w<x;k++)a+=(x-k*w)*P[i];return a},0);
function inv(D,Y,M){const n=D.length-1,mean=(Y[0]+2*D[0]*M)/3,G=[...Y,mean].map(x=>(x-mean)/2),q=G.slice(0,n).map((g,i)=>(g-G[i+1])/(D[i+1]-D[i]));return [M-q[0],...q.slice(1).map((v,i)=>q[i]-v),q.at(-1)]}
function rowInv(D,R,rows,cols,mean){const m=D.length,n=D[0].length;const T=[];let above=0;for(let j=m-1;j>=1;j--){const a=D[j],G=R[j].map(x=>(x-mean)/2);G.push(j===m-1?0:(R[j+1][0]-mean)/2+(D[j+1][0]-a.at(-1))*above);const u=G.slice(0,-1).map((v,i)=>(v-G[i+1])/(a[i+1]-a[i])-above);T[j]=[rows[j]-u[0],...u.slice(1).map((v,i)=>u[i]-v),u.at(-1)];above+=rows[j];}T[0]=cols.map((v,i)=>v-T.slice(1).reduce((a,x)=>a+x[i],0));return T;}

for(let n=2;n<=20;n++){
 const x=[0];for(let i=1;i<n;i++)x.push(x.at(-1)+1+i*i%7);
 const D=x.map(d=>d+x.at(-1)),P=D.map((_,i)=>(i*i+2*i+1)%17),M=P.reduce((a,b)=>a+b,0);
 if(inv(D,D.slice(0,-1).map(w=>RR(D,P,w)),M).some((p,i)=>Math.abs(p-P[i])>1e-8))throw n;
}
for(let h=2;h<=12;h++)for(let k=2;k<=14;k++){
 const d=Array.from({length:h},(_,j)=>Array.from({length:k},(_,i)=>j*(k*k+17)+i*i)),a=d.at(-1).at(-1);
 const D=d.map(row=>row.map(x=>x+a)),P=D.map((u,j)=>u.map((_,i)=>(i*i+11*j*j+13*i*j+7)%37));
 const cols=P[0].map((_,i)=>P.reduce((s,x)=>s+x[i],0)),rows=P.map(x=>x.reduce((s,p)=>s+p,0)),M=mu(D.flat(),P.flat());
 const R=D.map(row=>row.slice(0,-1).map(w=>RR(D.flat(),P.flat(),w)));
 for(const eps of [0,0.001]){
  const T=rowInv(D,R.map((row,j)=>row.map((x,i)=>x+eps*((3*i+j)%2?1:-1))),rows,cols,M);
  const err=T.flat().reduce((s,x,j)=>s+Math.abs(x-P.flat()[j]),0);
  const bound=D.slice(1).reduce((s,row)=>s+row.slice(1).reduce((v,x,i)=>v+4*eps/(x-row[i]),0),0);
  if(err>bound+1e-7)throw [h,k,err,bound];
 }
}
```
