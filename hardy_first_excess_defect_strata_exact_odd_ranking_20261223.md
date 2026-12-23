# First-excess defect strata: from runner-up to hundreds of certified ranks

2026-12-23. Following the independent even-gap proofs (Fermat's positive tensor, Gauss, Riemann, Kaczynski and Hardy 3c17ddb0), do not stop at two extrema. There is a uniform hierarchy separating entire higher defect strata, independent of lane count. At odd width there is even an exact ordered list of all two-defect values for b>=5. This uses the interval polymer law from 5c3d29c288bc6f733b9584b4cc4db4102c66c44b and the quantitative noncentral separation from 232dd99bef09b41abe31e878a82137160e54a9fb.

## Uniform two-sided removal tariff
Write C=binom(2b-1,b), L=2b-1, z=L/C and d=1-alpha=2/(b+1). Set
  T=((1-z)^(-2)+2/(1-z))/C,
  l=d(1-T)-z/(1-z)^2-d/[C(1-z)],
  u=d+z/(1-z)^2+dz/(1-z).
For any two specified same-sign adjacencies in a central antiperiodic word, flip the segment between them. The exact positive log-fiber gain is between 2l/C and 2u/C. The lower bound is the existing strict removal proof. The upper bound improves the previous absolute-change estimate: at each selected boundary the singleton gain is d/C; at length n>=2 there are at most n-1 affected *internal* intervals each with possible gain <=z^(n-1)/C. The one interval for which it is the final adjacency has possible gain <=d z^(n-1)/C, because all stay weights are unchanged and only its closing factor changes from alpha to 1 (or vice versa). Interpolate one activity at a time; log-partition derivative belongs to [0,1], so negative changes can be discarded for the upper bound. If both selected boundaries affect an interval, telescope its two changes, keeping the intermediate named activity. This is valid even though a one-toggle spin word is not globally consistent.

Let q be the number of extra pairs of defects over the minimum (0 for odd r, 1 for even r). Every central fiber F_q lies between F_max exp(-2qu/C) and F_max exp(-2ql/C). Consequently for q>=1, every q-pair fiber strictly beats every higher-pair central fiber whenever q(u-l)<l. This is a separation of all possible named layouts, not just the locally optimal one.

The noncentral gap is F_noncentral<=F_max/(1+1/W), with W=96,512,3136,4096 at b=5,6,7,8 respectively and W=16b^2 for b>=9, by 232dd99b. Thus every q-pair central fiber beats every noncentral fiber if 2qu(W+1)<C. (Use log(1+1/W)>=1/(W+1).) Define Q as the largest integer q satisfying BOTH strict inequalities. Whenever 0<=q<=Q and the stratum is nonempty, all its members beat every member of every subsequently indexed stratum and every noncentral fiber. Q is computed by two rational divisions with strict floors, not a scan of words. For b>=5, l>0 and u>l. All b>=6 have 2l>u: C>=462, z<=1/[6(b+1)]=d/12, T<4/C, 1/(1-z)<2. More sharply z<=1/42 gives z/(1-z)^2<2z and dz/(1-z)<z, so l>d(1-6/C)-2z and u<d+3z; these imply 2l>u. At b5 direct rational calculation suffices.

Table (central-only upper q; global upper q after taking minimum):
 b       5  6  7  8   9   10   11   12    13    14    15     16
 central 1  4 13 41 126  397 1272 4146 13720 46004 156053 534768
 global  1  1  1  3  46  158  546 1906  6728 23977  86152 311763
The table is a sufficient bound, not the optimal number of separated strata. For fixed b it holds for all widths; empty strata are ignored. Since C grows exponentially with b, the certified hierarchy rapidly expands. In fact asymptotically l~2/b, u-l~4b/C, so the central-limited Q is asymptotic to C/(2b^2); the noncentral limit is asymptotic to C/(64b). This explains the two different budget scales.

## Entire odd two-defect ranking
For odd r>=3, b>=5, the exact two-defect gap score is tr(A^r)-2g_(r-1)+g_k g_(r-2-k). Set k to the unique odd gap. As k takes the ordered values 1,3,...,r-2, the normalized odd factor h_k strictly decreases and the even complementary factor strictly decreases (because the complement decreases). Both factors are positive until the last even gap 0, which is negative. Thus all (r-1)/2 two-defect values are strictly ordered by increasing odd gap, each with exactly 2r named residues: r defect-pair positions, each with two choices of starting sign. They are the first (r-1)/2 distinct levels after the maximum, since q=1 is globally separated by the tariff and the noncentral proof (for b>=5, use the established all-two-defect separation even if the displayed sufficient Q is smaller).
In particular for odd r>=5 the third distinct global value has gap pair {3,r-5}; r=3 only has one possible pair. This does not classify internal ranks of higher even strata.

## Exact rational and finite replay
```js
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a<0n?-a:a}
const F=(n,d=1n)=>{let g=gcd(n,d);return [n/g,d/g]},
 add=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],
 sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),
 div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),strictFloor=a=>(a[0]-1n)/a[1];
let total=0;
for(let b=5;b<=20;b++){
 let B=BigInt(b),C=1n;for(let j=1;j<=b;j++)C=C*BigInt(2*b-j)/BigInt(j);
 let z=F(2n*B-1n,C),d=F(2n,B+1n),v=sub(F(1n),z),V=mul(v,v);
 let T=div(add(div(F(1n),V),div(F(2n),v)),F(C));
 let l=sub(sub(mul(d,sub(F(1n),T)),div(z,V)),div(d,mul(F(C),v))),
     u=add(add(d,div(z,V)),div(mul(d,z),v));
 let W=BigInt(({5:96,6:512,7:3136,8:4096})[b]??16*b*b);
 let q1=strictFloor(div(l,sub(u,l))),q2=strictFloor(div(F(C),mul(F(2n*(W+1n)),u)));
 console.log(b,String(q1),String(q2),String(q1<q2?q1:q2));
 let K=C*(B-1n)/(B+1n),L=2n*B-1n,A=[[0n,C,1n],[1n,C,0n],[L,K,0n]],
     D=[[1n,C,0n],[0n,C,1n],[0n,K,L]],
     mm=(X,Y)=>X.map(row=>[0,1,2].map(j=>row.reduce((s,v,i)=>s+v*Y[i][j],0n)));
 for(let r=3;r<=12;r++){
  let groups=new Map();
  for(let bits=0;bits<(1<<r);bits++){
   let count=0,M=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]];
   for(let i=0;i<r;i++){let defect=(bits>>i)&1;count+=defect;M=mm(M,defect?D:A)}
   if(count%2!==(r-1)%2)continue;
   let v=M[0][0]+M[1][1]+M[2][2],q=(count-(r-1)%2)/2,g=groups.get(q);
   if(!g)groups.set(q,[v,v]);else{if(v<g[0])g[0]=v;if(v>g[1])g[1]=v}
   total++;
  }
  for(let q=0;q<Math.min(Number(q1)+1,Math.floor((r-(r-1)%2)/2));q++)
   if(groups.get(q)[0]<=groups.get(q+1)[1])throw Error([b,r,q]);
 }
}
console.log(total); // 65472 named defect masks
```

## Three historical directions
- The two-signed rational Bring wheel excursion (103d45c0) controls both positive and negative excursions separately after a Mellin transfer. Here the two-sided polymer tariff similarly makes the sign of a local change essential; neither bound follows just from monotonicity.
- The Hall decoder's fixed-parameter gain and parity defect compression (774a4aa8) keeps actual marked two-parent rows. Our stratification allows the number of marked parity defects to be a genuinely bounded parameter despite unbounded physical width; the price of noncentral defects is a different budget.
- Cyclotomic Smith split-recovery layers (66f6982f) have even multiplicity for even uniformizer exponents and an initial two-direction failure at p=3. Here one cannot buy a single defect change because the antiperiodic boundary fixes total parity; the two-step tariff is the appropriate operation. These analogies suggest retaining both a parity index and a magnitude reserve in the ZRC actual-orbit model, not claiming an implication to Collatz, Gilbreath, or pi digits.
