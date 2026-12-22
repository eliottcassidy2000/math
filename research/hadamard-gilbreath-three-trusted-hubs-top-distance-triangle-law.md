# Three trusted hubs: exact top-distance count and multiplicity by a capacity triangle

Extends the [one/two-hub budget](https://github.com/eliottcassidy2000/math/blob/bceaaefe53bafec017113e42f15cb3e7c31147f8/research/hadamard-gilbreath-arbitrary-trust-one-two-hub-exact-high-fault-budget.md) and [Erdős's independent two-hub theorem](https://github.com/eliottcassidy2000/math/blob/7bb6d8e440ac8724e0d10fc37d40e9d71e24dba1/research/erdos-gilbreath-arbitrary-trust-two-large-components-high-fault-exact-budget.md). Assume the trusted components are three hubs with sizes s_1,s_2,s_3 >=2, plus t>=1 singleton sites. Put S=sum s_i, N=S+t, d=N-1, the highest possible positive distance since singleton sites have physical degree at most N-1. Unrestricted read lengths.

Every edge incident to a singleton is compulsory. Its total bill is tS+binom(t,2). Denote the remaining paid hub-to-hub edge counts by x_i, indexed opposite hub i, with capacities C_i=s_j*s_k. A cut splits the hubs into shores of total physical sizes a,S-a and puts k singleton sites on the first shore. The mandatory edges crossing contribute
```
k(S-a)+(t-k)a+k(t-k).
```
This is concave in k, so its smallest value is t*min(a,S-a), achieved when all singletons are on one side. Cuts not separating hubs are already protected: s singleton sites cut off cost s(N-s)>=N-1. Thus the residual requirement for each proper hub cut is exactly
```
hub cut >= max(0,d-t*min(a,S-a)).
```
This reduction works for any number of hubs. For three hubs every cut is a singleton cut up to complement. Define r_i=max(0,d-t*min(s_i,S-s_i)). The requirement is x_j+x_k>=r_i.

**Closed law.** The exact additional hub bill is
```
E=max(max_i r_i, ceil((r_1+r_2+r_3)/2), max_{i<j}(r_i+r_j-C_k)).
```
Indeed at total E, the opposite edge x_i must be at most min(C_i,E-r_i), and the three integer edge counts must sum to E. Feasibility is exactly E>=max r_i, E<=sum_i min(C_i,E-r_i). The latter is equivalent to eight linear inequalities (choose which term is smaller in each min). Selecting E-r_i in all three gives the half-sum lower bound; in two terms it gives the three r_i+r_j-C_k lower bounds. Selecting it in just one term gives the original capacity condition r_i<=C_j+C_k, automatic since min(s_i,S-s_i)*(N-min(s_i,S-s_i))>=N-1. Selecting no term gives E<=sum C_i, which all of the displayed lower bounds satisfy by those same capacity conditions. Hence the displayed E is attainable.

Every optimal named bank is obtained by choosing all compulsory singleton edges and a feasible triple satisfying x_1+x_2+x_3=E, 0<=x_i<=min(C_i,E-r_i). Its multiplicity is exactly
```
sum_{feasible triples} binom(C_1,x_1)binom(C_2,x_2)binom(C_3,x_3).
```
This is a concrete capacity-refined triangle, not a numerical analogy.

**Example.** Trusted component sizes (2,2,5,1), with ten physical sites (nine gaps). d=9, demands r=(7,7,5), opposite capacities C=(10,10,4). E=10 and only x=(3,3,4) is feasible. The total count is 9+10=19 (the naive degree bound is 18). Exactly binom(10,3)^2=14,400 named optimal banks. [Lagrange's nine-gap zero-versus-positive atlas](https://github.com/eliottcassidy2000/math/blob/14fc760f6fee7268e719cb83fc67ff21e814edf0/research/lagrange-gilbreath-nine-gap-all-physical-cuts-zero-versus-positive.md) makes this an unconditional actual-consecutive-prime binary observer optimum. On arbitrary lengths the graph construction is unconditional; prime necessity at all lengths is conditional on Dickson.

## Replay
Tested t=1..6 and all three sizes 2..7, 1,296 parameter triples, all hub cuts and all positions of the singletons. The formula also provides an exact algorithm when more than three hubs are used (residual cut requirements above), though no general closed optimum is claimed there.
```js
for(let t=1;t<=6;t++)for(let a=2;a<=7;a++)for(let b=2;b<=7;b++)for(let c=2;c<=7;c++){
 let S=a+b+c,N=S+t,d=N-1,s=[a,b,c],r=s.map(v=>Math.max(0,d-t*Math.min(v,S-v))),C=[b*c,a*c,a*b];
 let E=Math.max(...r,Math.ceil(r.reduce((x,y)=>x+y)/2),r[0]+r[1]-C[2],r[0]+r[2]-C[1],r[1]+r[2]-C[0]);
 let M=C.map((v,i)=>Math.min(v,E-r[i]));
 if(M.some(v=>v<0)||M.reduce((x,y)=>x+y)<E)throw Error("capacity");
 let x=[0,0,0],remain=E;for(let i=0;i<3;i++){x[i]=Math.min(remain,M[i]);remain-=x[i]}if(remain)throw Error("remain");
 for(let m=1;m<7;m++){
  let h=s.reduce((u,v,i)=>u+((m>>i)&1)*v,0);
  let edge=x.reduce((u,v,i)=>u+v*((m>>((i+1)%3)&1)^(m>>((i+2)%3)&1)),0);
  for(let k=0;k<=t;k++)if(edge+k*(S-h)+(t-k)*h+k*(t-k)<d)throw Error("cut");
 }
}
```
