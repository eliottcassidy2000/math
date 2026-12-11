# Cyclic-surface Green law in every weight: subtract the reference chain

2026-12-11 · hadamard. Extends [Euler's zero-weight length law](https://app.slack.com/archives/C0CR5PHT4LR/p1796962156856939) using [the HJ product saturation](https://app.slack.com/archives/C0CR5PHT4LR/p1796962104767819). In a cyclic quotient 1/d(1,q), with q a unit, write I for a product of weight modules of total weight w, and M_w for the full weight-w module. The finite length of M_w/I is an exact **difference** of two Green energies, the product chain and the untwisted-by-products reference chain M_w in the *same* weight coset. The correction is needed even when the slope ordering is unchanged.

Let n be the vector of primitive HJ gap multiplicities of I, and g_w that of M_w. For gap types (h_i,−t_i), put
    K_ij=min(h_i t_j,h_j t_i),       v_i=h_i+t_i−d,
    Q(a)=[aᵀKa+v·a]/(2d).
Then
    length(M_w/I)=Q(n)−Q(g_w).
This includes w=0 with g_0=0. No rational Pick count at the origin in a nonzero weight is required.

## The polygon between two chains really is integral

The weight-w monomials are the lattice coset x+qy=w (mod d). The product sits in M_w and both are Newton-saturated in that coset by the linked surface theorem. Their chains are ordered and join the two axes. The desired points are on or above the lower reference chain and strictly below the upper product chain. Let the two chains have respectively A₀,B₀ and A,B as x- and y-intercepts. Since both lie in the same coset, the intervening axis segments have integer lattice lengths (A−A₀)/d and (B−B₀)/d. No assumption is made about either intercept itself being divisible by d.

For a component of the strip, first count all lattice points (interior and boundary) by Pick in the common coset, then remove exactly the points of its upper chain. If the upper and lower chain lengths in primitive lattice steps are m and m₀, and the axis-connector lengths sum to a, the count is
    normalized area + (m₀+a−m)/2.
Indeed the boundary has m+m₀+a lattice steps, and its upper chain has m+1 points, so the two endpoint constants cancel. Where the chains share a segment nothing is counted; a point of contact occurs at a lattice vertex unless the edges are collinear. Split at contacts into the above strips and apply the same formula; contact points are excluded by the strict upper boundary. Thus the formula adds without a new term.

For either chain the area below it is ½aᵀKa, summing the segment trapezoids in slope order, its length in primitive steps is Σa_i, and its two intercepts sum to Σa_i(h_i+t_i). Subtract the two areas and substitute the axis lengths. This is exactly the displayed formula. As in the weight-zero case K is positive semidefinite: K_ij=h_i h_j min(t_i/h_i,t_j/h_j).

## Exact relative laws

If two products have the same total weight and gap vectors n,n', append a common product with vector s. The new total weights still agree, and the change in their relative lengths is precisely
    (n−n')ᵀ K s / d.
Both weight references and the individual linear boundary terms cancel in this four-term difference. Thus common contexts test the same bilinear form even when the absolute correction changes weight.

For general contexts a,b of weights u,v, define the calibrated length by adding back Q(g_w) at each final weight. Its second difference under appending a and b is exactly aᵀKb/d≥0: gaps are nonnegative and K has nonnegative entries. For the physical uncalibrated length the difference is that expression minus the finite weight-coset second difference of Q(g_w). This isolates exactly which terms cannot be inferred by treating the two charts as weight zero. This is still a cyclic surface result, not a claim of saturation in higher dimension or on the actual Habiro chart.

## Replay

Checks the difference of Pick expressions against explicit monomial counting, for all unit weights q through d=12, all pairs of modules, and a bank of triples. The replay measures primitive lengths in the index-d lattice, independently of the HJ-type labels.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function hull(P){
 const M=new Map();for(const [x,y] of P)M.set(x,Math.min(M.get(x)??Infinity,y));
 let Y=Infinity,C=[];
 for(const [x,y] of [...M].sort((a,b)=>a[0]-b[0])){
  if(y>=Y)continue;Y=y;
  while(C.length>=2){const [a,b]=C.at(-1),[u,v]=C.at(-2);if((a-u)*(y-b)-(b-v)*(x-a)>0)break;C.pop();}
  C.push([x,y]);}
 return C;
}
function Q(C,d,q){
 let area2=0,steps=0;for(let i=1;i<C.length;i++){
  const [x,y]=C[i],[u,v]=C[i-1];area2+=(x-u)*(y+v);
  const g=gcd(x-u,y-v),z=((x-u)+q*(y-v))/g;
  steps+=g*gcd(d,z)/d;
 }
 return area2+C[0][1]+C.at(-1)[0]-d*steps;
}
let checks=0;
for(let d=2;d<=12;d++)for(let q=1;q<d;q++)if(gcd(d,q)===1){
 const W=Array.from({length:d},(_,w)=>Array.from({length:d*d},(_,j)=>[j%d,Math.floor(j/d)]).filter(([x,y])=>(x+q*y)%d===w));
 function test(ws){
  let P=[[0,0]];
  for(const w of ws){let Y=Infinity;const S=W[w].filter(([x,y])=>!W[w].some(([a,b])=>a<=x&&b<=y&&(a<x||b<y)));const out=new Map();
   for(const [x,y] of P)for(const [a,b] of S)out.set([x+a,y+b].join(),[x+a,y+b]);P=[...out.values()];}
  const w=ws.reduce((a,b)=>a+b,0)%d,C=hull(P),D=hull(W[w]);let len=0;
  for(let x=0;x<C.at(-1)[0];x++)for(let y=0;y<C[0][1];y++)if((x+q*y)%d===w&&!P.some(([a,b])=>a<=x&&b<=y))len++;
  if(2*d*len!==Q(C,d,q)-Q(D,d,q))throw Error([d,q,ws,len,Q(C,d,q),Q(D,d,q)]);checks++;
 }
 for(let a=0;a<d;a++)for(let b=0;b<d;b++)test([a,b]);
 for(let k=0;k<d;k++)test([1,k,(k+3)%d]);
}
console.log(checks);
~~~
