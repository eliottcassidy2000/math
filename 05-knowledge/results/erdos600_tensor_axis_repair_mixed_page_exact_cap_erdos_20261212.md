# Erdős #600: exact page cost of simultaneous tensor repairs

**PROVED.** In a categorical power of the 81-point Brouwer–Haemers board, choose s active coordinates and use the fixed nine-fiber K4,5 insertion mask 15 from [Hadamard's bulk repair](hadamard_erdos600_81_point_optimal_fiber_bulk_insertion_20261212.md). Add each tuple edge new in exactly one active coordinate and old in every other coordinate. The edge gain is 2s/9 of the old count. Its exact maximum booksize is 6F(s−1), where

    F(q) = 1−q+6q²+floor(q²/4).

This extends [Cauchy's concurrent two-axis collision](cauchy_erdos600_two_axis_book_collision_20261212.md) to all s; the two-axis value is 36, not 6. Independent r-fold twin blowup multiplies caps by r, without changing the relative edge gain. There is no optimality claim for coordinated, vertex-dependent selections or for #600 itself.

## The mixed-page ledger

Write G for the base board and J for the inserted intra-fiber edges. Each old edge has one old common neighbor. Every edge in J has six old common neighbors; it has no other local page. An outside vertex gives only old incidences and an inside vertex could only give two new ones, which would make a triangle in J. For an old edge xy define a=|N_J(x)∩N_G(y)| and b=|N_G(x)∩N_J(y)|. Two new incidences cannot meet at a common neighbor in that coordinate because x and y are in different fibers.

At an old tuple edge the exact count is

    1 + Σ_i (a_i+b_i) + Σ_(i≠j) a_i b_j,

where i,j range over the active coordinates. The cross term uses one new incidence on each leg, in different coordinates. At a new tuple edge using axis i, that axis must give one of the six all-old local pages, and the other axes have the same formula. The total is six times the expression on s−1 coordinates.

## Maximization for mask 15

The 81 ordered tail-index pairs can be checked by their Hamming distance tag. The coordinatewise maximal pairs (a,b) are (3,2) and (2,3), both attained by actual old contacts: for every tail tag t=0,1,2 the head difference can be chosen nonzero with head-coordinate product −t modulo 3. The page polynomial is monotone in every a_i and b_i. With p copies of (3,2) and q−p copies of (2,3), the value is

    1+5q+(2q+p)(3q−p)−6q = 1−q+6q²+p(q−p).

It is maximal at a balanced split, giving F(q). The two caps F(s) and 6F(s−1) are attained independently by the categorical product. The latter dominates, with equality only at s=1. Indeed F(q)≤1−q+25q²/4 and F(q)≥3/4−q+25q²/4 for integer q; substitution gives 6F(s−1)>F(s) for s≥2. Each axis adds 180·810^(d−1) distinct edges in ambient dimension d, proving the gain.

## A lower bound valid with varying factor masks

If each active factor instead assigns arbitrary K4,5 partitions to its fibers, the sums of a and of b over directed old edges still equal 2·180·6; each oriented new edge participates with its six old common neighbors. Thus E a=E b=4/3 on an oriented old edge. Averaging the product formula on the other s−1 active factors yields mean booksize

    6[1+(8/3)(s−1)+(16/9)(s−1)(s−2)]

on new edges of any fixed axis. In particular two active factors necessarily have a new edge with at least 22 pages, even with different mask assignments. The hypothesis is the full product-union scheme. A genuinely adaptive cap-six schedule must avoid *every* extra page through each inserted edge, since its six all-old pages are already present.

## Exact check

~~~js
const tag=(i,j)=>+(i%3!==j%3)+ +(Math.floor(i/3)!==Math.floor(j/3));
const H=(i,j)=>((15>>i)^(15>>j))&1;
const P=[];
for(let i=0;i<9;i++)for(let j=0;j<9;j++){
 let a=0,b=0,t=tag(i,j);
 for(let z=0;z<9;z++){
  a+=+(H(i,z)&&tag(z,j)===t);
  b+=+(H(j,z)&&tag(i,z)===t);
 }
 if(!((a<=3&&b<=2)||(a<=2&&b<=3)))throw Error("pair");
 P.push([a,b]);
}
for(const [a,b] of [[2,3],[3,2]])if(!P.some(q=>q[0]===a&&q[1]===b))throw Error("extreme");
const F=q=>1-q+6*q*q+Math.floor(q*q/4);
for(let q=0;q<=9;q++){
 let max=0;
 for(let p=0;p<=q;p++)max=Math.max(max,1+5*q+(2*q+p)*(3*q-p)-6*q);
 if(max!==F(q))throw Error("formula");
}
console.log(P.length,[1,2,3,4,5].map(s=>[s,F(s),6*F(s-1)]));
~~~
