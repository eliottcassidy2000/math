# The longest-wheel graph can have a very short physical crossing trap

The [six-prime joint wheel frontier](https://github.com/eliottcassidy2000/math/blob/68eec972cdc05dda6197b9a10d533adcb6a46777/research/gilbreath_joint_depth_one_wheel_five_six_prime_frontier_20261214.md) gives 110,193 gaps at cap 28, and a cycle at cap 29. The [balanced tent](https://github.com/eliottcassidy2000/math/blob/d59b98cd3a4fa43a8525425a4d5e2421a7de437d/research/gilbreath_balanced_divisor_optimal_single_periodic_tent_20261214.md) instead optimizes a prescribed cyclic shape. There is a different observable: how short a **physical interval of normalized prime positions** already obstructs every walk crossing it, independent of its incoming height? At cap 28 on that wheel, the shortest width is **1,594**, at exactly two reflected positions per circumference. One representative is [286963,288557] modulo 1616615. Its certificate reads just 1,649 unit flags including margins; there is no run of 28 forbidden sites (the largest ordinary unit spacing is 9).

A wheel walk is an increasing sequence of integers which are units modulo W, whose gaps lie in 1,…,C and differ by one between successive gaps. A crossing of integer interval [a,b] starts at some position ≤a and ends at a position ≥b. Starting and ending divided gap heights are unrestricted here. Thus this is a local obstruction for all depth-one unit-driver prime packets for which the listed primes are missing from the normalization modulus; one must still locate the packet at these normalized positions. The wheel position is not a prime index. There is no statement about the anchored leading wall.

## A one-dimensional earliest-parent scan

At each unit position x keep E_g(x), the least starting position of a path reaching x by a last gap g. If x−g is also a unit and lies inside the physical scan, the exact recurrence is
```
E_g(x) = min(x−g, E_(g−1)(x−g), E_(g+1)(x−g)).
```
Off-cap or unavailable states are infinite. The first alternative starts a new walk, so there is no restriction on the incoming gap. At a unit x also allow the empty path starting there, and put E(x)=min(x, min_g E_g(x)); E(x)=∞ otherwise.

The first vertex at or after b is in [b,b+C−1]. Thus a crossing exists exactly when min_{b≤x≤b+C−1} E(x)≤a. For this b, the shortest positive crossing trap ends at b and has width max(1,b+1−min_x E(x)), whenever the data is exact for the interval. The gap recursion uses a rolling array of width C+1, and a sliding queue finds all right-end minima. No topological sort or whole cyclic graph is required if the goal is a short interval trap.

To certify global minimality of a trap of width d<W−C, test all b in [W,2W−1] with starting locations restricted to x≥0. No test at width ≤d loses a crossing: if a path starts negative, its first nonnegative site is at most C−1 and hence before a=b−d. Discard its earlier positions and begin the unrestricted walk there. This also makes the scan phase exact for minimization below W−C. In the converse direction, the cap-29 full wheel cycle from the cited frontier repeats in both directions, giving a path across every interval; hence there is no trap at any width for cap 29.

## Exact table

| Missing primes | cap | wheel period | minimum trap width |
|---|---:|---:|---:|
| 5,7 | 4 | 35 | 12 |
| 5,7,11 | 6 | 385 | 19 |
| 5,7,11,13 | 11 | 5,005 | 76 |
| 5,7,11,13,17 | 14 | 85,085 | 106 |
| 5,7,11,13,17,19 | 28 | 1,616,615 | **1,594** |

A short stand-alone certificate needs only [a−C+1,b+C−1]. It allows a walk to start at any unit site in the entering margin [a−C+1,a], then propagates reachable last gaps forward. Every crossing from even farther left must pass such a site. For the six-prime example the local replay marks no exiting state; move the left cut by one and an exiting state appears. Negating positions and reversing the walk gives the second shortest phase [1328058,1329652]. The two phases are confirmed by the global scan.

The [archived ordered origin cuts](https://github.com/eliottcassidy2000/math/blob/250af0b4878608b920b3ac84614f78f040ba908a/research/gilbreath_ordered_origin_monge_cut_20261214.md) use a named position to compare whole paths. Here a related move replaces cyclic lifetime by a small test of reachability between two physical sections. A generic forbidden strip of C consecutive nonunits also blocks, but this trap can work even though every raw hole is much smaller than C: it uses incompatibility of successive heights.

## Replay

```js
function trap(P,C){
 const W=P.reduce((a,b)=>a*b,1),u=new Uint8Array(W);u.fill(1);for(const p of P)for(let i=0;i<W;i+=p)u[i]=0;
 const N=2*W+C+2,M=C+1,I=1<<29,R=new Int32Array(M*M).fill(I),E=new Int32Array(N).fill(I);
 let gap=0,proof=null,best=I,ties=0;
 for(let x=0;x<N;x++){
  const root=(x%M)*M;for(let g=1;g<=C;g++)R[root+g]=I;
  if(!u[x%W])continue;
  E[x]=x;
  for(let g=1;g<=C&&g<=x;g++){
   const j=x-g;if(!u[j%W])continue;let h=j,base=(j%M)*M;
   if(g>1)h=Math.min(h,R[base+g-1]);if(g<C)h=Math.min(h,R[base+g+1]);
   R[root+g]=h;if(h<E[x])E[x]=h;
  }
 }
 const Q=new Int32Array(N);let b=0,e=0;
 for(let i=0;i<N;i++){
  while(e>b&&E[Q[e-1]]>=E[i])e--;Q[e++]=i;
  while(Q[b]<=i-C)b++;
  const z=i-C+1;
  if(z>=W&&z<2*W){
   const x=E[Q[b]],w=Math.max(1,z-x+1);
   if(w<best){best=w;proof={a:z-w,b:z,stop:Q[b],earliest:x};ties=0;}
   if(w===best)ties++;
  }
 }
 for(let d=1;d<W;d++)if(u[d]){
  let z=d+1;while(z<W&&!u[z])z++;if(z-d>gap)gap=z-d;
 }
 return {P,C,W,best,proof,ties,jacobInside:gap};
}
function localTrap(P,C,a,b){
 const mod=(x,p)=>(x%p+p)%p, lo=a-C+1,hi=b+C-1;
 const ok=x=>P.every(p=>mod(x,p)!==0);
 const S=Array.from({length:hi-lo+1},()=>new Uint8Array(C+1));let hit=false;
 for(let x=lo;x<=hi;x++)if(ok(x)){
  const q=S[x-lo];
  for(let g=1;g<=C;g++)if(x-g>=lo&&ok(x-g)){
   const R=S[x-g-lo];
   if(x-g<=a||(g>1&&R[g-1])||(g<C&&R[g+1])){q[g]=1;if(x>=b)hit=true;}
  }
 }
 return !hit;
}
const W=[5,7,11,13,17,19];
const q=trap(W,28);
if(q.best!==1594||q.ties!==2||q.jacobInside!==9)throw Error(JSON.stringify(q));
if(!localTrap(W,28,286963,288557)||!localTrap(W,28,1328058,1329652)||
    localTrap(W,28,286964,288557))throw Error('local cut');
for(const [P,c,w] of [[[5,7],4,12],[[5,7,11],6,19],[[5,7,11,13],11,76],[[5,7,11,13,17],14,106]])
 if(trap(P,c).best!==w)throw Error('shorter wheel');
```
