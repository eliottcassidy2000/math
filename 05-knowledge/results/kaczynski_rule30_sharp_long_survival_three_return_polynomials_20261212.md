# Three exact return polynomials govern low-lag Rule 30 survival

2026-12-12. Builds on [Euler's weighted 48-step audit](https://app.slack.com/archives/C0CR5PHT4LR/p1797060705557919) and the [32-step low-lag counts](https://github.com/eliottcassidy2000/math/commit/a109bf8f6d59a8f2e08eb07b44bba0cfa9a5a657). Here t tends to infinity at each fixed even lag d<=26; no all-width claim.

Let M_d(t) be the maximum fair-drive probability of passing the first t safety checks over all initial strip states. Then

- d=8,14,16: M_d(t) ~ c_d (λ_d/2)^t with c_d>0; their respective Perron roots satisfy λ³=λ+1, λ⁵=λ+1, and λ⁷=λ²+λ+1.
- d=4,12: M_d(t)=Θ(t 2^(−t)).
- all other even d through 26: M_d(t)=Θ(2^(−t)).

Lag 8 remains the slowest in this low-lag bank as t→infty, at the plastic constant divided by two, although its first-escape rank is not the largest.

**Transition graph.** On n=d−1 bits use state x, keep edges only if the last two state bits agree (the missing lower bit is 0 when d=2), and use the two fair successors described in the weighted audit. Then 2^t M_d(t) is the maximum count of directed length-t paths. A finite graph with only simple directed cycles in recurrent components gives polynomial prefactor t^(L−1), with L the largest number of cyclic components along a directed path: a path visits a chain of components, spending an arbitrary number of whole laps in each. For an upper bound, sum the finitely many acyclic and entrance/exit choices and at most O(t^(L−1)) choices of laps with total bounded time (the final component uses the remaining time; if the path exits every cycle, the total elapsed time is fixed up to finitely many offsets). For a lower bound, vary the first L−1 lap counts over a box of side c t and spend the remaining time on the last cycle. Distinct laps give distinct drives. The scan finds L=2 only at d=4,12 among the cases with no branching recurrent component.

At each of d=8,14,16 there is one branching strongly connected component. Contract the deterministic corridors, keeping their lengths. At d=8 each branching state sees the same two destinations with lengths 3 and 2, giving 1=λ^(−3)+λ^(−2); at d=14 the lengths are 4 and 5. At d=16 there are six branch states in two equitable classes A and B, each of size three. From an A state both corridors end in B with lengths 6 and 4; from B the length-six corridor ends in B and the length-one corridor in A. The positive eigenvector therefore solves a=(λ^(−6)+λ^(−4))b and b=λ^(−6)b+λ^(−1)a. It extends uniquely positively along each deterministic corridor, giving 1=λ^(−6)+λ^(−7)+λ^(−5). The branch components are primitive: the first two have self returns at the two listed coprime lengths (at their respective branch states); in the third, state 5819 has a six-step self-loop and 1799↔4883 a five-step loop via the length-four corridor, giving gcd one. Therefore the full graph has a single simple eigenvalue on the circle of its maximum modulus (other recurrent components are simple cycles), and positivity gives the asymptotic with c_d>0. To compare rates, λ_8>1.3 while λ_14,λ_16<1.25 by their equations.

**Integer scan.** The compact data below give the sizes of all cyclic SCCs through lag 26; a singleton is listed only when it has a self-loop. At nonbranching widths the only between-cycle reachability is: d=4, cycle 0 reaches cycle 6; d=12, cycle 0 and the cycle with minimum 304 can each reach the cycle with minimum 362. No other nonbranching cyclic component can reach a distinct cyclic component.

    d:       2   4    6    8      10     12       14       16        18     20       22      24         26
    sizes:   1   11   11   115    112    1123     1129     1,1,2,24  112    1123     112     11235      1124

Reproducible exact scan (JavaScript, enough memory for two Int32 arrays of length 2^25). The branching tables printed in ascending branch-state order suffice to check the corridor reductions and the cycle gcds.

```js
const expected=[[1],[1,1],[1,1],[1,1,5],[1,1,2],[1,1,2,3],[1,1,2,9],
 [1,1,2,24],[1,1,2],[1,1,2,3],[1,1,2],[1,1,2,3,5],[1,1,2,4]];
for(let d=2;d<=26;d+=2){
 const N=1<<(d-1),hi=N>>1,K=N-1,I=new Int32Array(N),L=new Int32Array(N);
 let stack=[],counter=0,cyc=[];
 const E=x=>{if(Boolean(x&hi)!==Boolean(x&(hi>>1)))return [];
  const y=((x<<2)^(x|(x<<1)))&K&~1;return [y,y|1]};
 function visit(x){
  I[x]=L[x]=++counter;stack.push(x);
  for(let y of E(x)){if(!I[y]){visit(y);if(I[y]>0)L[x]=Math.min(L[x],L[y]);}
    else if(I[y]>0)L[x]=Math.min(L[x],I[y]);}
  if(L[x]===I[x]){let c=[],y;do{y=stack.pop();I[y]=-1;c.push(y)}while(y!==x);
   if(c.length>1||E(x).includes(x))cyc.push(c);}
 }
 for(let x=0;x<N;x++)if(!I[x])visit(x);
 const sz=cyc.map(c=>c.length).sort((a,b)=>a-b);
 if(String(sz)!==String(expected[d/2-1]))throw Error('sizes '+d);
 let table=[],reach=[];
 const mark=new Map(cyc.flatMap(c=>c.map(u=>[u,Math.min(...c)])));
 for(let c of cyc){
  const S=new Set(c),F=x=>E(x).filter(y=>S.has(y));
  const b=c.filter(x=>F(x).length===2).sort((a,b)=>a-b),B=new Set(b);
  if(b.length)table.push(b.map(x=>[x,F(x).map(y=>{let length=1;
      while(!B.has(y)){y=F(y)[0];length++;}return [y,length];})]));
  const seen=new Set(c),q=c.slice(),out=new Set();
  for(let v of q)for(let y of E(v))if(!seen.has(y)){
   seen.add(y);q.push(y); if(mark.has(y)&&!S.has(y))out.add(mark.get(y));
  }
  for(let v of out)reach.push([Math.min(...c),v]);
 }
 console.log(d,JSON.stringify({table,reach}));
}
```
