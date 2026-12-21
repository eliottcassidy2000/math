# Every repeated Pascal window has an exact covering radius

This extends [Fermat’s short repeated-window law](https://github.com/eliottcassidy2000/math/blob/beb562c53ea55abf5963e6a76ff15f88187674bb/research/fermat-gilbreath-pascal-repeated-window-covering-radius.md) to any observation length, then applies it to the overlapping schedules behind [Littlewood’s 2,450-gap certificate](https://github.com/eliottcassidy2000/math/blob/ebc5cf8be0be66e700b9ecfec3f3f38f648946fb/research/littlewood-gilbreath-2450-terminal-gaps-32-layers.md). The bounds below constrain a specific parity-charge ledger, not the nonlinear triangle.

Let r(j,L) be the binary covering radius of the j free Pascal columns 0,…,j−1 on L consecutive time ticks. A shift of the starting tick is invertible on these columns by Pascal translation, so start at zero. For j>0 let R be the least power of two ≥j, put h=R/2, and write L=kR+d with 0≤d<R. Set B=⌊k/2⌋R+(k mod 2)d. Then:
```
r(0,L) = L
r(R,L) = B                            if j=R
r(j,L) = B + r(j−h, ℓ)                if h<j<R
ℓ = max(0,d−h) when k is even
ℓ = max(0,h−d) when k is odd.
```
As usual r(j,L)=0 if j≥L. This includes arbitrarily many periods, not just one or two. For example r(5,7)=1, r(5,8)=2, and r(5,26)=11.

## Why balanced repeated reports give the exact maximum

On one frame write the codeword as (a,a⊕v), where a is arbitrary and v is the lower Pascal code with j−h free columns. Compare each pair of residues across the two halves. Let n and m be their numbers of observations, and D and E the signed differences between their 0 and 1 report counts. For fixed v, the best choice of the local a costs
```
(n+m−|D+(−1)^v E|)/2
```
mismatches. Replace D,E by their signs times the least possible magnitude of the same parity, zero or one. Neither absolute value, for either choice of v, can increase: both even become zero; one odd stays at least one before replacement; if both are odd, equal signs give magnitude at least two on the aligning choice and at least zero on the opposing choice. Thus balanced reports maximize the best attainable mismatch count **simultaneously in both branches**. The baseline is floor(n/2)+floor(m/2); only when both counts are odd is there a residual mismatching XOR label. Every label on these pairs is attainable by choosing the signs of the balanced observations. The pairs with odd counts on both sides occupy a single consecutive window of length ℓ in the lower frame. Translating that window leaves its code unchanged. Summing the baselines over residues gives B and taking the residual covering radius gives the formula. Full freedom at j=R reduces to balancing each residue separately.

## Consequence for a two-direction height ledger

Let g(j,q) be the first L with r(j,L)≥q. This is a lower bound on the number of ticks needed to certify q odd charges in appended column j+1, even allowing the baseline in every window to be chosen independently and optimally. A layer charging q_ℓ can only start once the same column has its previous cap and the preceding column has its current cap. Therefore replace the actual local stopwatch in Littlewood's ledger by the optimistic update
```
T(ℓ,j) = max(16,T(ℓ−1,j),T(ℓ,j−1)) + g(j,q_ℓ),
```
with zero on uninitialized boundaries. Induction gives a lower bound on every actual finishing time. This is a maximum over paths through a rectangular array, rather than a sum along a single list of columns. At the deadline 4,692,519, for s equal layers with quotas 8192/s except for a final quota one smaller, the largest widths not excluded by this test are:

| Layers | Ceiling |
|---:|---:|
| 4 | 1,143 |
| 8 | 1,862 |
| 16 | 2,366 |
| 32 | 2,670 |
| 64 | 2,817 |
| 128 | 2,845 |
| 256 | 2,772 |

For 32 layers the optimistic 2,670th finishes at 4,690,191, the next at 4,693,263. Littlewood actually attains 2,450 with the real anchored parity stream. The gap between attained and optimistic counts can reflect both unfavorable local baselines and incompatibility of their locally best windows. These ceilings do not rule out unequal quotas, different charge rules, or genuinely longer Gilbreath appends.

## Replay

Multi-source Hamming-cube BFS checked all 221 instances 0≤j≤12, 0≤L≤16 against the formula. Code below reproduces the exact test and the ceiling table.

```js
function rad(j,L){
 if(L<=0||j>=L)return 0;
 if(j===0)return L;
 const R=2**Math.ceil(Math.log2(j)),h=R/2,k=Math.floor(L/R),r=L%R;
 const base=Math.floor(k/2)*R+(k%2)*r;
 if(j===R)return base;
 return base+rad(j-h,k%2?Math.max(0,h-r):Math.max(0,r-h));
}
function ceil(Ls,N=4692519){
 let A=new Int32Array(4096);
 for(let q of Ls){let t=0;
  for(let j=0;j<A.length;j++){
   let lo=0,hi=3*(j+q)+4;
   while(hi-lo>1){let m=(hi+lo)>>1;if(rad(j,m)<q)lo=m;else hi=m;}
   if(rad(j,hi)<q)throw Error('bracket');
   t=Math.max(t,A[j],16)+hi;A[j]=t;
  }
 }
 let w=A.findIndex(t=>t>N);return [w,A[w-1],A[w]];
}
function brute(j,L){
 let q=new Int32Array(1<<L),seen=new Uint8Array(1<<L),i=0,z=0,d=0,rad=0,C=[0];
 for(let k=0;k<j;k++){let w=0;for(let t=0;t<L;t++)if((t&k)===k)w|=1<<t;C=C.concat(C.map(c=>c^w));}
 for(let w of C)if(!seen[w]){seen[w]=1;q[z++]=w;}
 while(i<z){let w=q[i++];rad=Math.max(rad,seen[w]-1);for(let b=0;b<L;b++){let x=w^(1<<b);if(!seen[x]){seen[x]=seen[w]+1;q[z++]=x;}}}
 return rad;
}
let tests=0;
for(let j=0;j<=12;j++)for(let L=0;L<=16;L++){
 const a=rad(j,L),b=brute(j,L);
 if(a!==b)throw Error([j,L,a,b]);tests++;
}
if(tests!==221)throw Error(tests);
const expect=[1143,1862,2366,2670,2817,2845,2772];
for(const [i,s] of [4,8,16,32,64,128,256].entries()){
 const Q=Array(s).fill(8192/s);Q[s-1]--;
 const row=ceil(Q);
 if(row[0]!==expect[i])throw Error(row);
 console.log(s,row);
}
```
