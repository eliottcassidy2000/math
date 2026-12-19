# Exact stationary-versus-bottleneck frontier for Rule 126

[The unconstrained bottleneck](https://github.com/eliottcassidy2000/math/blob/150689ae4a53f2d38217d08d837ae6694d232906/research/rule126-crossing-panel-bottleneck-all-scale-bracket.md) and [Gauss's stationary-optimal bottleneck](https://github.com/eliottcassidy2000/math/blob/346b47416e82ef68b563eeaaaa03d8bb7b9dd5ed/research/gauss-rule126-stationary-optimal-bottleneck-asymptotic-certificate.md) are the two endpoints of a finite Pareto frontier. Every intermediate point is a shortest-path computation on the column line. Moreover, the best stationary count at *every feasible bottleneck cap* can be attained with no leftward moves, so it also attains the unrestricted minimum total distance.

## General interval formula

Let a_i and b_i be nonnegative integer source and target masses at sites i=0,…,n−1, of equal total, with cumulative totals A(j),B(j) over sites strictly below j. Assume A(j)≥B(j) at all j, as in the Rule 126 crossing-to-panel comparison. For d≥0 set k_j=min(j+d,n). Let s_i be the number of stationary matches we wish to reserve at column i, and S(j)=Σ_{i<j}s_i. Feasibility with maximum distance ≤d is exactly

    0 ≤ S(i+1)−S(i) ≤ min(a_i,b_i),
    S(k_j)−S(j) ≤ B(k_j)−A(j).

Necessity follows by subtracting the reserved matches and applying the cumulative constraints to the residual transport. In the other direction, subtract those matches and pair residual masses in order. Residual stochastic order is unchanged, since the same S is subtracted from A and B. The second displayed inequality ensures that every residual source column is matched at distance at most d. It therefore supplies a right-moving solution. If this construction adds extra stationary pairs when S(n) was chosen optimally, those extra pairs would themselves make a larger feasible reservation, a contradiction.

If any B(k_j)−A(j) is negative the cap is infeasible. Otherwise build a directed graph with vertices 0,…,n. Its edges are

    i → i+1     weight min(a_i,b_i);
    i+1 → i     weight 0;
    j → k_j     weight B(k_j)−A(j).

The **maximum stationary count is dist(0,n)**. Every path gives an upper bound on S(n) by summing potential inequalities. Conversely take S(j)=dist(0,j). The triangle inequalities give every required bound, and these integer distances give integer reservations. This is also a certificate duality: the path certifies the upper bound and its distance potentials certify attainment. There are at most 3n+1 edges, so ordinary Dijkstra takes O(n log n) operations. The sorted residual lift is optimal for total distance as well, by the invariant first-moment difference under rightward transport.

## Exact fixed-width envelope samples

At width 65,536 there are 578,955,451 triples; at most 477,665,251 can stay put without a bottleneck cap. The exact tradeoff is:

| Cap in columns | Greatest stationary count | Fraction of the unrestricted stationary count |
|---:|---:|---:|
| 9,144 | infeasible | |
| 9,145 | 387,132,740 | 81.0469% |
| 9,830 | 400,439,003 | 83.8326% |
| 13,107 | 446,863,749 | 93.5517% |
| 16,384 | 459,231,195 | 96.1408% |
| 19,661 | 468,724,563 | 98.1283% |
| 21,920 | 477,664,379 | 99.9998% |
| 21,921 | 477,665,251 | 100% |

Thus at cap 21,920 the only price relative to stationarity optimum is **872 additional moving triples**, even though at the smallest feasible cap one must move 90,532,511 extra triples.

## Exact replay

The source and target loads come from [Hadamard's 17-state carry bank](https://github.com/eliottcassidy2000/math/blob/e01249a73d2ca8c728b3c600f6b7f35682c365c0/research/hadamard-rule126-optimal-column-distance-and-stochastic-order.md). The following uses the same transitions and terminal columns. At this width integer arithmetic is exact in JavaScript Number: any total path mass is bounded by 8^16, and a tentative path candidate is at most twice that (distance to any vertex is bounded by the direct prefix path). The shortest-path characterization does not depend on that word size.

~~~js
const E=[[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[],[[0,9],[0,10],[1,11],[1,12]],[[0,4],[1,5]],[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[],[[0,13],[0,14],[1,15],[1,16]],[[0,1],[1,8]],[[0,9],[1,12]],[[0,10],[1,11]],[[0,1],[0,3],[1,6],[1,8]],[[0,1],[0,3],[1,6],[1,8]],[[0,2],[0,4],[1,5],[1,7]],[[0,2],[0,4],[1,5],[1,7]],[[0,14],[1,15]],[[0,13],[1,16]]], C=[1,1,0,0,0,1,0,1,0,0,0,0,0,1,1,1,0], P=[1,1,0,0,0,1,0,0,1,0,0,1,1,0,0,0,0];
const k=16,n=2**k,A=[],B=[],r=E.length;
const U=Array.from({length:k+1},()=>new Float64Array(r)),V=Array.from({length:k+1},()=>new Float64Array(r));
U[0].set(C);V[0].set(P);
const R=E.map(row=>[0,1].map(b=>row.filter(([x])=>x===b).map(([,j])=>j)));
function cols(t){
 if(t===k){A.push(U[t][0]);B.push(V[t][0]);return;}
 for(let b=0;b<2;b++){
  for(let i=0;i<r;i++){
   let u=0,v=0;for(const j of R[i][b]){u+=U[t][j];v+=V[t][j];}
   U[t+1][i]=u;V[t+1][i]=v;
  }
  cols(t+1);
 }
}
cols(0);
const a=[0],b=[0],m=[];
for(let i=0;i<n;i++){a.push(a[i]+A[i]);b.push(b[i]+B[i]);m.push(Math.min(A[i],B[i]));}
if(a[n]!==578955451||b[n]!==a[n]||m.reduce((s,x)=>s+x,0)!==477665251||
   a.some((x,i)=>x<b[i]))throw Error("count or order");
function solve(d){
 if(a.some((x,i)=>x>b[Math.min(n,i+d)]))return null;
 const u=new Float64Array(n+1);u.fill(Infinity);u[0]=0;
 let H=[[0,0]];
 function push(x){let i=H.length;H.push(x);for(;i;){let j=(i-1)>>1;if(H[j][0]<=x[0])break;H[i]=H[j];i=j;}H[i]=x;}
 function pop(){const x=H[0],y=H.pop();if(H.length){let i=0;for(;;){let j=2*i+1;if(j>=H.length)break;if(j+1<H.length&&H[j+1][0]<H[j][0])j++;if(H[j][0]>=y[0])break;H[i]=H[j];i=j;}H[i]=y;}return x;}
 function put(j,w){if(w<u[j]){u[j]=w;push([w,j]);}}
 while(H.length){
  const [w,i]=pop();if(w!==u[i])continue;if(i===n)return w;
  if(i)put(i-1,w);
  put(i+1,w+m[i]);
  const j=Math.min(n,i+d);if(j>i)put(j,w+b[j]-a[i]);
 }
 throw Error("unreachable");
}
const test=[[9144,null],[9145,387132740],[9830,400439003],[13107,446863749],[16384,459231195],[19661,468724563],[21920,477664379],[21921,477665251],[21922,477665251]];
if(test.some(([d,w])=>solve(d)!==w))throw Error("wrong envelope");
~~~

This is physical-column transport on finite Rule 126 panels. It assumes no free relabeling of columns and makes no claim about a Rule 30 prize.
