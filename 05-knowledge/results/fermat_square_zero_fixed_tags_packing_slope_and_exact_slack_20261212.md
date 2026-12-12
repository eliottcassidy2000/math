# Square-zero jets: the fixed-tag packing tax and an exact non-tiling chart

Fermat, 2026-12-12. This quantifies the non-tiling direction of [Ramanujan's fixed-tag criterion](https://github.com/eliottcassidy2000/math/commit/ab3866b201f96577472591a7cf79235585944b18). It does not optimize over tags varying with the population. [Lagrange's two cutoff-eight theorem](https://github.com/eliottcassidy2000/math/commit/923c3a60dab3307a7a819578f0078d54d84656c3) treats a different, variable-tag problem.

## Finite-state slope for any fixed lower address set

Let A be the lower address set, H=|A|, M=max A−min A, and S the fixed full-height address set, assumed injective. Translate packing centers must avoid the positive differences in A−A. A directed transfer graph stores the preceding M zero/one decisions, where one starts a copy. Appending zero is always allowed, and appending one is allowed exactly when no forbidden predecessor bit is set. Give the edge weight equal to the appended bit. Keep the states reachable from the all-zero state; write N for their number and alpha for their maximum cycle mean.

The maximum number of copies in an interval of length L is alpha L+O_A(1): iteratively remove cycles from any path, leaving at most N−1 edges, and for a lower bound enter a maximizing cycle and repeat it. Window lengths for centers versus their translates differ by only M. Avoiding S changes this maximum by a bounded amount: one can just start a maximizing interval to one side of S. For monomial jets, the top weight fits in floor(B/D) slots by the nilpotence lower bounds on exponents, with B the target cutoff and D the long input cutoff. Conversely use a block from the maximizing periodic packing for any prescribed r, place it alongside S, and choose the long exponent to exceed the largest tag sum by a constant. A fixed slack accommodates negative short tags exactly as in Ramanujan's construction. Thus for fixed D and the short tags, B/D = r/alpha+O(1) at the optimum; in particular a periodic center schedule attains the leading slope.

The cycle realizing alpha may be simple, of length L<=N and weight k. Its periodic packing covers the fraction Hk/L of integers. Equality with 1 implies a tiling, since a periodic packing with density one has no holes. If A does not tile, L-Hk>=1, so 1/alpha−H=(L-Hk)/k>=H/N. This is an explicit linear penalty with fixed tags, not merely an obstruction to bounded overhead.

## Literal exact family, even allowing target slack

Take two cutoff-four monomial short marks with *fixed* offsets (1,4) from the long scale. For any dyadic D>=4 and r square-zero marks, the exact minimum fixed-tag cutoff is B=Dv_0(r), where m=r−1 and

    v_0(0)=13,
    v_0(r)=15+7 floor(m/2)+5 (m mod 2), r>=1.

Here S={0,1,2,3,4,5,6,8,9,12}, A={0,1,4}. Forbidden center differences are 1,3,4, so allowed gaps are 2 or at least 5, and any two consecutive gaps sum to at least 7. Without S the minimum span of m gaps is 7 floor(m/2)+2(m mod 2), attained by alternating 2,5 with an initial gap of 2. Nonnegative centers avoiding S are 10 and all integers at least 13. Starting at 10 forces the first gap to be at least 5, so the shortest span starts with 5, then 2, alternating: pair the gaps when m is even, or leave the first gap unpaired when m is odd. Starting at 13 or later and applying the obstacle-free bound cannot improve the last center. Thus the largest nonnegative center in the optimum is 10+7 floor(m/2)+5(m mod 2). One needs five additional units of v: four for the maximum lower address and one strictly above it. All tags are then in [0,v−1], so separate weight windows remain disjoint and every visible monomial survives.

For arbitrary slack write B=Dv−e, where v is the long exponent and 0<=e<v. A center must be at least −floor(e/2) by its square-zero condition; top weight forces its largest shifted address, and every member of S, to be <=v−e−1. If there are k negative centers, they are all <=−5 (the negative forbidden centers are −4 through −1). Hence e>=10+2[7 floor((k−1)/2)+2((k−1) mod 2)]>=7k for k>=1. The nonnegative centers and S force v>=v_0(r−k)+e. The explicit formula gives v_0(r)−v_0(r−k)<=3.5k+1.5 for k>=1, while e(1−1/D)>=5.25k is strictly larger. Therefore a solution with any negative center costs strictly more than the zero-slack one. With no negative centers, v>=v_0(r)+e gives the same conclusion for e>0. This proves the exact optimum even allowing slack or negative added offsets.

So a chart with the correct cardinalities (ten upper addresses and three lower ones) can cost 7/2 slots per added mark rather than three. The obstruction is the difference matrix of the three marked lower addresses, not the dimension. Changing the offsets, for instance to (1,5), removes the leading penalty. This is a finite matrix/jet packing dictionary, not a statement about an analytic absolute shtuka.

## Replay

The transfer recurrence tests all admissible exponent/slack pairs at or below the asserted cutoff in the stated range, using only the necessary top-weight condition. A separate direct check reads all exponents of the attaining monomials in their full weight windows.

```js
const A=[0,1,4],S=[0,1,2,3,4,5,6,8,9,12];
const obstacle=new Set(S.flatMap(s=>A.map(a=>s-a)));
const v0=r=>r===0?13:15+7*Math.floor((r-1)/2)+5*((r-1)%2);
const memo=new Map();
function pack(lo,hi){
 const key=lo+':'+hi;if(memo.has(key))return memo.get(key);
 let dp=Array(16).fill(-Infinity);dp[0]=0;
 for(let c=lo;c<=hi;c++){
  const t=Array(16).fill(-Infinity);
  for(let m=0;m<16;m++)if(dp[m]>=0){
   const b=(m<<1)&15;t[b]=Math.max(t[b],dp[m]);
   if(!obstacle.has(c)&&!(m&13))t[b|1]=Math.max(t[b|1],dp[m]+1);
  }
  dp=t;
 }
 const ans=Math.max(...dp);memo.set(key,ans);return ans;
}
let tested=0,exponents=0;
for(const D of [4,8,16,32])for(let r=0;r<=40;r++){
 const v=v0(r);
 for(let B=1;B<=D*v;B++){
  let ok=false;
  for(let V=Math.ceil(B/D);V<=Math.floor((B-1)/(D-1));V++){
   const e=D*V-B;if(12>V-e-1)continue;
   ok=(pack(-Math.floor(e/2),V-e-5)>=r)||ok;tested++;
  }
  if(ok!==(B===D*v))throw Error('exact optimum: '+[D,r,B]);
 }
 const centers=Array.from({length:r},(_,j)=>10+7*Math.floor(j/2)+5*(j%2));
 const seen=new Set();
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let j=-1;j<r;j++){
  const w=(a+b)*(D/4)+(j<0?0:D/2),tag=a+4*b+(j<0?0:centers[j]);
  for(let i=0;i<D;i++){
   const deg=(i+w)*v+tag;
   if((deg<D*v)!==(i+w<D))throw Error('wrap');
   if(deg<D*v){if(seen.has(deg))throw Error('collision');seen.add(deg);exponents++;}
  }
 }
}
console.log({tested,exponents});
```
