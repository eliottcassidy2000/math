# Arbitrary trusted intervals: one and two nontrivial components, exact high-fault budget

[Neményi's all-cut theorem](https://github.com/eliottcassidy2000/math/blob/5bd347f98d6e7426bf157d2c6bf72431ef3b7be0/research/nemenyi-gilbreath-eight-gap-all-physical-cuts-and-arbitrary-trusted-intervals.md) reduces the paid apex observer to a complete capacitated multigraph on trusted components. The edge capacity between components of sizes s_i,s_j is s_i*s_j, because each physical pair is a distinct report. This note evaluates the minimum paid count for one or two nontrivial components in the high-fault regime. By the literal all-cut zero-positive atlases the result holds on actual seven- and eight-gap prime windows whenever such a trusted partition occurs. General lengths are unrestricted positive tapes, and actual prime zero-test necessity follows conditionally from [Dickson](https://github.com/eliottcassidy2000/math/blob/6edeeb35c45d610f3557a3d0395f2e41852d7443/research/hadamard-gilbreath-every-cut-zero-versus-nonzero-dickson.md).

## One hub
Let the trusted component have M>=2 physical sites and there be t>=1 singleton components. For required edge connectivity d with t<=d<=M+t-1, the exact minimum count is
```
td - binom(t,2).
```
Indeed all singleton degrees must be >=d, and their internal edges count twice in those degrees but once in the bill, so the bound follows from at most binom(t,2) singleton edges. Attain by taking the complete singleton graph and d-t+1 distinct physical reads from each singleton to the hub. Any cut can be represented by s singleton nodes on the side away from the hub, and its size is s(d-s+1)>=d for 1<=s<=t<=d. Therefore exactly binom(M,d-t+1)^t optimal banks occur: equality forces the full singleton clique and all singleton degrees equal d. For smaller distances d>=2 the usual minimal d-edge-connected simple graph on t+1 vertices gives ceil((t+1)d/2), but the high-fault formula above is the new capacity-sensitive case. For d=1 the optimal bank is a spanning tree. 

## Two hubs
Let the two trusted components have A,B>=2 physical sites, and there be t>=1 singleton components. For required distance t+1<=d<=A+B+t-1, the exact count is
```
max(ceil((t+2)d/2), td - binom(t,2) + max(0,d-tA,d-tB)).
```
The first term is the degree sum. In the second, the singleton degrees force at least td-binom(t,2) edges incident to singletons, and hub degrees each force at least d-tA or d-tB direct hub-to-hub edges. These two charges are disjoint.

Construction: retain all singleton edges; each singleton requires a=d-t+1 hub contacts. Its count to A must lie within [l,u]=[max(0,a-B),min(A,a)]. Set X to the integer nearest ta/2 in [tl,tu]. Choose individual counts x_i differing by at most one with sum X, each in [l,u]. Choose y_i=a-x_i contacts to B. Finally take x=max(0,d-X,d-ta+X) hub-to-hub edges. Algebra gives x=max(0,ceil(d-ta/2),d-tA,d-tB); adding C(t,2)+ta gives the stated count. The capacity x<=AB follows from d<=A+B+t-1, since d-tA<=AB and d-tB<=AB. For t>=2 and d>=t+1 the middle term ceil(d-ta/2) is at most1; for t=1 it is ceil(d/2)<=AB.

Check every cut. A shore containing no hubs has s singleton vertices and exactly s(d-s+1)>=d edges. The same argument applies by complement if both hubs are present. If the cut separates the hubs, put s singleton vertices on the A side. Its size is
```
H_A + sum_(i in S)(a-2x_i) + s(t-s),
H_A=x+X, H_B=x+ta-X.
```
The average linear interpolation between H_A and H_B would replace each x_i in the subset by X/t. The error in sum x_i is at most s(t-s)/t, because x_i differ by at most one (compare the average on S with that on its complement). Hence for t>=2 the cut size is at least
```
(1-s/t)H_A + (s/t)H_B + s(t-s)(1-2/t) >= d.
```
For t=1 there are no nontrivial intermediate s. This proves global edge connectivity, not merely degree feasibility. Distinct physical contacts can be selected arbitrarily within each pair of trusted components; this is an unrestricted interval-length result.

## Checks
Exhaustive all-bank enumeration for A=B=2,t=1,2,3 gives optimum row (distance 1..max):
- t=1: 2,3,5,6
- t=2: 3,4,6,8,10
- t=3: 4,5,8,10,13,15.

The construction was also checked on 6,400 parameter combinations, t=1..10, A,B=2..9 and all d in the stated range. Every cut was tested and every count matched the formula.

```js
for(let t=1;t<=10;t++)for(let A=2;A<=9;A++)for(let B=2;B<=9;B++)
 for(let d=t+1;d<=t+A+B-1;d++){
  let a=d-t+1,l=Math.max(0,a-B),u=Math.min(A,a);
  let X=Math.max(t*l,Math.min(t*u,Math.floor(t*a/2)));
  let x=Math.max(0,d-X,d-t*a+X);if(x>A*B)throw Error("capacity");
  let E=[];for(let i=0;i<x;i++)E.push([0,1]);
  for(let v=2;v<t+2;v++){
   let z=Math.floor(X/t)+(v-2<X%t);
   for(let i=0;i<z;i++)E.push([0,v]);
   for(let i=0;i<a-z;i++)E.push([1,v]);
   for(let w=v+1;w<t+2;w++)E.push([v,w]);
  }
  let pred=Math.max(Math.ceil((t+2)*d/2),t*d-t*(t-1)/2+Math.max(0,d-t*A,d-t*B));
  if(E.length!==pred)throw Error("count");
  for(let s=2;s<(1<<(t+2));s+=2){
   let k=0;for(let [u,v] of E)if(((s>>u)^(s>>v))&1)k++;
   if(k<d)throw Error("cut");
  }
 }
```
The two-hub result explains why merely pricing the number of trusted intervals is not enough: their connected component sizes impose genuine capacity bottlenecks. The high-degree observer can spend more than ceil(kd/2) after contraction, despite all coordinates belonging to the same physical height frame.
