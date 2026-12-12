# Erdős #592: exact whole-star mismatch for two canonical laws

2026-12-12. Work on the [actual nested Darby overlap](https://github.com/eliottcassidy2000/math/blob/cab6bef115d3be713f236de2e5d591246b8f83bf/05-knowledge/results/euclid_erdos592_actual_nested_shift_cone_overlap_20261212.md), with d marked edges that are links in the outer cone and spokes in the inner cone. Each patch uses the [canonical 28/43 tag law](https://github.com/eliottcassidy2000/math/commit/234e8264a2709091e7c0a2d72f70a2869ed48af5). We do not claim that arbitrary optimal laws on these cones must be the canonical ones.

**Result.** For d≥1 the total variation between the two full d-bit star laws is
```
T_d = [6 − 2·(1/2)^d − 3·((1/3)^d + (2/3)^d) − 2·((1/4)^d + (3/4)^d)]/43.
```
The optimum test is simply “all edges present or all edges absent”; neither the full word nor the intermediate Hamming counts give a stronger test. T₁=0, T₂=31/516, and T_d increases strictly to 6/43. On this induced union, the smallest worst-case total variation from the two prescribed **full patch laws**, among all joint laws supported on triangle-free choices, is exactly T_d/2. This is a local-law repair metric, not a maximum possible coverage.

## Proof

Record an omission as 1. Draw K=3 with probability 27/43 or K=4 with probability 16/43, then use independent uniform tags. On the link side, conditioning on the tags a,b at the incoming edge and pivot, omissions are iid Bernoulli(p) with p=b/K if a≥b and p=0 otherwise. On the spoke side, conditional on the terminal tag b, the omissions are iid Bernoulli(q) with q=(b−1)/K. Thus for fixed K the first mixing law has atom (K−1)/(2K) at 0 and mass (K−b+1)/K² at b/K; the second has mass 1/K at 0,1/K,…,(K−1)/K. Weight and subtract:
```
43(μ_link − μ_spoke) = 2δ₀ + 4δ₁ − δ_(1/2) − 3δ_(2/3) − 2δ_(3/4).
```
The atom at 1 is essential. A nonunanimous observed string annihilates both endpoint atoms and has strictly negative mass difference, since all three inner Bernoulli parameters yield it with positive probability. The two unanimous strings have positive difference for d≥2: at d=1 the differences are zero, and the magnitude of every negative term decreases strictly with d. Summing the positive differences gives T_d. This explains the two-bit result and the large-star saturation by a single binary test. In particular even arbitrarily many role-changing edges in this arrangement have smaller variation than the [two-spoke directed fan-versus-disjoint test](https://github.com/eliottcassidy2000/math/blob/5934b54f4620b6de6b1df8e81375e9a8a30f870d/05-knowledge/results/littlewood_erdos592_directed_fan_disjoint_wedge_lift_receipt_20261212.md), whose value is 13/86>6/43. The two are different overlaps.

For sharp patch repair, a common interface law is at distance at least T_d/2 from one of the prescribed star laws by the triangle inequality. Choose the midpoint of the two star laws and, after drawing a common word from it, independently draw the two patches using their original conditional laws given that word. These conditionals exist for every word because each mixing law has a positive mass at an interior parameter. Every retained triangle lies in one of the patches by the induced-overlap construction, and both conditional laws are supported on triangle-free selections. Changing just the interface weights moves each full patch law by exactly its star displacement, so equality holds. The midpoint leaves the shared one-edge probabilities unchanged; it need not preserve all the nonshared probabilities. Thus the finding does not rule out a different optimal global selector or solve #592.

## Receipt

The checker compares individual word weights from exact tag counts to the signed mixing formula through d=40, then restores binomial multiplicities for total variation; it includes the d=2 regression. Use Node; success is silent. A rule that equates the interface laws based on the single-edge margins fails at d=2.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const pow=(u,n)=>BigInt(u)**BigInt(n);
const abs=x=>x<0n?-x:x;
function bin(n,j){let z=1n;for(let i=1;i<=j;i++)z=z*BigInt(n+1-i)/BigInt(i);return z;}
for(let d=1;d<=40;d++){
 const D=43n*pow(12,d+2);let tv2=0n,tot=0n;
 for(let j=0;j<=d;j++){
  let L=0n,S=0n;
  for(const [K,w] of [[3,27],[4,16]]){
   const sf=BigInt(w)*(D/(43n*pow(K,d+2)));
   for(let b=1;b<=K;b++)for(let a=1;a<=K;a++){
    const p=a>=b?b:0,q=b-1;
    L+=sf*pow(p,j)*pow(K-p,d-j);
    S+=sf*pow(q,j)*pow(K-q,d-j);
   }
  }
  const A=pow(12,d),q=d-j;
  const exact=(j===0?2n*A:0n)+(q===0?4n*A:0n)-pow(6,d)-3n*pow(8,j)*pow(4,q)-2n*pow(9,j)*pow(3,q);
  ok(144n*exact===L-S,"signed mixture");
  if(d>=2)ok((exact>0n)===(j===0||j===d),"wrong witness event");
  tot+=bin(d,j)*exact;tv2+=bin(d,j)*abs(exact);
 }
 ok(tot===0n,"mass conservation");
 const num=6n*pow(12,d)-2n*pow(6,d)-3n*(pow(4,d)+pow(8,d))-2n*(pow(3,d)+pow(9,d));
 ok(num*2n===tv2,"wrong distance");
 if(d===2)ok(516n*num===31n*D/144n,"two-bit regression");
}
```

## Sharpening: the exact link cost when the outer shared star is forced

The canonical-versus-canonical mismatch above is not the strict global-capacity argument. [Astra's simultaneous nested lift and compactness argument](https://github.com/eliottcassidy2000/math/blob/136c351343aca994ff83ebba6df88980eaa323ee/05-knowledge/results/erdos592_darby_nested_shift_cones_strict_capacity_drop_erdos_20261212.md) pins the outer law and the inner *ordinary tail* law at the exact isolated optimum, but allows an arbitrary pinned inner label correlated with the regime. In that limiting kernel set-up, we can optimize the entire pinned interface, not just its second moment.

Let α be the conditional omission rate of each inner shared spoke. The whole exchangeable star is forced to have the **outer link** law. Its empirical omission rate converges to the mixing parameter, so the law of α has the following atoms, with weights in units of 1/43:
```
α       0     1/4   1/3   1/2   2/3   3/4   1
weight  15    4     9     3     6     2     4
```
The inner ordinary tail is rigid, with K=3 or 4 and respective masses 27/43 and 16/43. Following Astra, the special omission mass α allocated against the inner tail can contribute at most G_K(α) to retention beyond the ordinary omission rate 15/43. The function G_K packs omission mass first onto the highest 1−b(T) levels (1,1−1/K,…,1/K). Its values in units of 1/144 are:
```
K=3     0    36    48    64    80    84    96
K=4     0    36    45    63    75    81    90
```
At every atom K=3 is weakly best. The bound from using K=3 at every atom nonetheless is *attainable*: allocate the required 16 units of K=4 mass among α=0 and α=1/4, where the rows agree (e.g. 12 and 4 units). Then draw the pinned omission on the largest inner levels, partially using the last level as needed. The exact maximum averaged additional contribution is 1800/(43·144)=25/86. Therefore the mixed link from an inner shared spoke to an ordinary successor can be retained with probability at most **55/86**, exactly **1/86** below the required 28/43, when both the outer shared law and the inner rigid tail are frozen. The bound is sharp for that constrained interface: choose the maximally allowed link whenever at least one spoke is omitted. Given the seed, the pinned bits are iid Bernoulli(α); their full law agrees with the outer interface, and the ordinary tail and shared spoke marginals remain 28/43.

This is a quantitative cost in the **exact-rigidity** limit, not a numerical gap for full Darby capacity, because near-optimal tails need not satisfy the same two exact polygon rows. It gives a target to bound by stability. Replay of the polygon optimization:
```js
const A=[0,3,4,6,8,9,12], W=[15,4,9,3,6,2,4];
const G=(k,p)=>Array.from({length:k},(_,j)=>Math.max(0,Math.min(12/k,p-j*12/k))*(12-j*12/k)).reduce((a,b)=>a+b,0);
const G3=A.map(p=>G(3,p)),G4=A.map(p=>G(4,p));
if(G3+""!=="0,36,48,64,80,84,96"||G4+""!=="0,36,45,63,75,81,90")throw Error("polygon table");
const cap=W.reduce((s,w,i)=>s+w*G3[i],0), K4=[12,4,0,0,0,0,0];
if(K4.reduce((a,b)=>a+b,0)!==16||K4.some((w,i)=>w>W[i]))throw Error("regime weights");
if(K4.reduce((s,w,i)=>s+w*(G3[i]-G4[i]),0)!==0||cap!==1800||W.reduce((s,w,i)=>s+w*A[i],0)!==180)throw Error("sharp bound");
if(cap+2160!==55*72||13*144-cap!==72)throw Error("link gap");
```
