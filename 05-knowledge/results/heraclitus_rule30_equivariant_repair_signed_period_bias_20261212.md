# Rule 30 optimal repairs have an exact arithmetic bias by spatial period
December 12, 2026. [Hadamard's one-bit theorem](hadamard_rule30_equivariant_one_bit_all_periods_20261212.md) gives all-width rotation-equivariant repairs attaining both the minimum assignment count and the minimum Hamming sum, with agreement optimal at every horizon. It leaves a signed question: how many edited orbits add a one and how many remove a one? The answer is fixed by the period alone, independent of the choice of necklace matching. The input/output period decomposition uses the same divisibility idea as [Riemann's odd-divisor inversion for missing necklaces](riemann_rule30_necklace_inverses_exact_spatial_period_lifts_20261212.md), but the statistic here is signed Hamming weight, not a preimage count.

## The one-step signed law

Let b_d be the number of primitive labeled mixed width-d rows with a negative signed-tile return. For d>1 put c_d=b_d/d (the number of edited period-d input orbits in any minimum-assignment repair), and put c_1=1 for the forced constant edit. Write

    ν_d = μ(d) + 1_{2|d} μ(d/2).

Among minimum-assignment repairs attaining the sharp Hamming sum, the numbers of period-d orbits whose edited output adds or removes one in each fundamental period are respectively

    U_d = (c_d+ν_d)/2,     D_d = (c_d−ν_d)/2.

This holds for every d dividing the working width n, including d=1. Thus the imbalance is μ(d) for d odd, zero for d≡2 mod 4 or 8|d, and −μ(d/4) for d≡4 mod 8. It is always at most one orbit in absolute value. For example d=3,4,5 each has one downward edit and no upward edit; d=11 has seven upward and eight downward; d=12 has twelve upward and eleven downward.

For a labeled n-ring, one such changed orbit causes exactly one flip of its specified sign at **each physical site** as its d distinct source rows are visited. For n≥3 the full per-site upward and downward counts are exactly equal, each half of Σ_{d|n} c_d. This is stronger than global signed balance: the split is invariant even after isolating each period, whose bias can be nonzero.

## Proof and temporal extension

Let F be Rule 30 on the indicated ring, and wt the number of ones. Define the full defect per site and the primitive defect per site by

    A_h(m) = (1/m) Σ_{all width-m x} [wt(x)−wt(F^h(x))],
    Q_h(d) = (1/d) Σ_{primitive width-d x} [wt(x)−wt(F^h(x))].

Equivariance makes F^h commute with repetition, so partitioning width-m words by least period gives A_h(m)=Σ_{d|m}Q_h(d). Ordinary Möbius inversion gives Q_h(d)=Σ_{m|d}μ(d/m)A_h(m). It is also the net directional Hamming cost per site from the output of F^h to the output of any rotation-equivariant permutation on the period-d layer: that permutation must permute the primitive targets, so its summed output weight equals the summed input weight there. The claim remains true on a larger ring of width n divisible by d, since repetition repeats the differences at every site and the d distinct rotations cancel the choice of site. In particular this applies to P^h for any equivariant repair P, whether or not it optimizes an h-step Hamming objective.

For h=1, A_1(1)=A_1(2)=1. At width 1 Rule 30 sends both inputs to zero; at width 2 each site is one on one input instead of two. For width m≥3 the left input bit is independent uniform and toggles the output, so A_1(m)=0. This gives Q_1(d)=ν_d. Hadamard's Hamming optimum forces distance one in the fundamental word of every edited orbit (distance n for the constant edit); equivariance makes its sign the same throughout its source orbit. Therefore U_d+D_d=c_d and U_d−D_d=ν_d. At n≥3 the full per-site difference is Σ_{d|n}ν_d=A_1(n)=0.

For any fixed h, only rings of width m≤2h can contribute to A_h. On the infinite line, the time-h output at site i uses the input at i−h by XOR with a function of the other inputs between i−h+1 and i+h. Induction proves that left-permutive form: only the leftmost of the three time-(h−1) arguments sees the new leftmost variable. For m≥2h+1 the whole interval has distinct torus sites, making the output balanced. Thus the signed temporal bias for **all** spatial periods is determined by at most 2h short-ring defects, whether or not there is an optimal Hamming repair at depth h. As checks, the short-ring values A_h(1),…,A_h(2h) are (1,1,1,2) at h=2 and (1,1,4,0,−1,0) at h=3.

## Consequence for asymmetric costs

For a fixed period layer the difference of upward and downward flip counts is invariant even among repairs not attaining the Hamming minimum. Minimizing their sum therefore also minimizes any nonnegative weighted sum with separate prices for the two signs, even if these prices vary by period and physical site. Indeed equivariance makes the count of each sign constant across sites within a layer, and the remaining cost is a nonnegative multiple of the total Hamming cost plus the fixed signed term. Hadamard's repair attains the minimum in each period simultaneously and retains the all-horizon agreement optimum. This is a weighted **one-step editing** claim, not an h-step Hamming optimality claim.

## Replay

The code checks the full and primitive signed statistics at the first five horizons and widths through 12 (40,950 word–horizon comparisons), and cross-checks the directional orbit table from literal primitive missing rows.

```js
const N=12,pc=x=>x?1+pc(x&(x-1)):0;
const mu=x=>{let m=1;for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;m=-m;if(x%p===0)return 0;}return x>1?-m:m;};
const ds=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>n%i===0);
const rot=(x,n)=>((x<<1)&((1<<n)-1))|(x>>(n-1));
function period(x,n){let y=x,d=0;do{y=rot(y,n);d++;}while(y!==x);return d;}
function F(x,n){let y=0;for(let i=0;i<n;i++)y|=((x>>((i+n-1)%n)&1)^((x>>i&1)|(x>>((i+1)%n)&1)))<<i;return y;}
const A=Array.from({length:6},()=>[0]),B=Array.from({length:6},()=>[0]),tab=[];let comparisons=0;
for(let n=1;n<=N;n++){
 const M=1<<n,p=Array.from({length:M},(_,x)=>period(x,n)),f=Array.from({length:M},(_,x)=>F(x,n)),inv=Array(M).fill(0);
 f.forEach(y=>inv[y]++);
 const missed=inv.filter((v,x)=>v===0&&p[x]===n&&n>1).length;
 let y=Array.from({length:M},(_,x)=>x);
 for(let h=1;h<=5;h++){
  y=y.map(z=>f[z]);let all=0,prim=0;
  for(let x=0;x<M;x++){
   const g=pc(x)-pc(y[x]);all+=g;if(p[x]===n)prim+=g;comparisons++;
  }
  A[h][n]=all/n;B[h][n]=prim/n;
  const want=ds(n).reduce((s,m)=>s+mu(n/m)*A[h][m],0);
  if(want!==B[h][n]||(n>2*h&&all!==0))throw Error([n,h]);
 }
 const nu=mu(n)+(n%2===0?mu(n/2):0), changes=n===1?1:missed/n;
 if(B[1][n]!==nu||!Number.isInteger((changes+nu)/2)||changes<Math.abs(nu))throw Error('directions');
 tab.push([n,(changes+nu)/2,(changes-nu)/2]);
}
console.log({comparisons,tab,hTwo:A[2],hThree:A[3]});
```
