# Exact Smith calibration costs on noncyclic order trees, with corrupted replies

The [binary sign gadget](gauss_three_mask_binary_sign_gate_all_primes_20261210.md) turns each twist at every prime into a read of the exact order of the twisted unit. In the dyadic chart the phase group is **not cyclic**. Its last comparison is among four leaves, not two. For complete recovery of the unit modulo 2^n, n>=3, the exact costs are
```
fixed, no errors:          3 * 2^(n−3)
adaptive, no errors:       n
fixed, t corrupted replies: (4t+3) * 2^(n−3).
```
At n=1 the phase is unique; at n=2 it has two possibilities, with one error-free query or 2t+1 fixed queries. A corrupted reply means an arbitrary corruption of one comparison's whole order; repeated identical queries are allowed and are charged separately. These costs concern the order-valued twist oracle, not an arbitrary extra invariant outside the gadget.

## General order tree theorem

For a finite abelian p-group G written additively, the order probe at y returns ord(x−y). Write p^m for the exponent and Omega_a={x:p^a x=0} for a=0,…,m. This probe reads the least a for which x and y are in the same coset of Omega_a. The coset hierarchy is a regular rooted tree with b_a=|Omega_a|/|Omega_(a−1)| children going from radius a to radius a−1. For nontrivial G the exact costs are
```
fixed with t arbitrary errors: [|G|/b_1] * [b_1(t+1)−1];
adaptive and error-free:        sum_(a=1)^m (b_a−1).
```
For fixed probes, any two leaves in a last parent have equal readings unless the probe is at one of the two leaves. If their multiplicities are c_i,c_j, separating with t errors requires c_i+c_j>=2t+1. Summing the least feasible integer multiplicities in a b-child parent gives b(t+1)−1: if the minimum is at least t+1 the cost is larger; otherwise each other count is at least 2t+1 minus that minimum, attaining the bound with one count t and all others t+1. With this design, two leaves in distinct last parents are also separated: if their own counts add to only 2t, another leaf in either one's parent distinguishes them at least once. The resulting order words thus have Hamming distance at least 2t+1, the exact condition for unique decoding of t arbitrary errors.

For adaptive error-free recovery, try at most b_a−1 children of the current parent, using a comparison to any leaf in the selected child. For the lower bound, at each parent an adversary rejects all newly tried children until just one remains; all these probes lie outside the survivor so cannot help with deeper choices. This costs the claimed sum, including the last parent. In an abelian group with more than one prime, the global order gives all primary-coordinate orders simultaneously. Both formulas become maxima across the primary factors (not sums): align each factor's fixed bank with padding or its adaptive schedule with finished-factor fillers. A lower bound follows by keeping all other coordinates fixed, with the same t corrupted global answers allowed. The trivial group takes zero queries.

For dyadic units at n>=3, C2 × C_(2^(n−2)) has b_1=4 and n−3 preceding binary levels. In residue language the four-member last parents consist of units with the same square, so the robust bank can be constructed without choosing a generator. The small replay exhausts all error-free fixed banks and decision trees through n=5, and directly checks the proposed robust distances for t<=3.
```js

const ord=(z,m)=>{let x=z,d=1;while(x!==1){x=x*z%m;d++;}return d;};
function check(n){
 const q=2**n,U=Array.from({length:q/2},(_,i)=>2*i+1),N=U.length, all=(1<<N)-1;
 const E=U.map(y=>U.map(x=>ord(x*y%q,q))); // inverse marks as a set are also all units
 const partitions=E.map(row=>[...new Set(row)].map(d=>row.reduce((m,v,i)=>m|((v===d)<<i),0)));
 const D=new Map();
 function solve(m){
   if(!(m&(m-1)))return 0;
   if(D.has(m))return D.get(m);
   let best=N;for(const B of partitions){const p=B.map(x=>x&m).filter(Boolean);if(p.length>1)best=Math.min(best,1+Math.max(...p.map(solve)));}
   D.set(m,best);return best;
 }
 let fixed=N;for(let S=1;S<=all;S++){
   let k=0;for(let x=S;x;x&=x-1)k++;
   if(k>=fixed)continue;
   const sign=new Set(U.map((_,i)=>E.filter((_,j)=>S>>j&1).map(row=>row[i]).join()));
   if(sign.size===N)fixed=k;
 }
 if(n>=3&&(fixed!==3*2**(n-3)||solve(all)!==n))throw Error("optimum");
 if(n>=3)for(let t=0;t<=3;t++){
   // Last parents are cosets modulo the subgroup of units squaring to one.
   const reps=new Map();const leaves=U.map((u,i)=>{
     const block=u*u%q;
     if(!reps.has(block)){reps.set(block,i);return t;}
     return t+1;
   });
   const bank=U.flatMap((u,i)=>Array(leaves[i]).fill(E[U.indexOf(U.find(v=>u*v%q===1))]));
   let dist=Infinity;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)dist=Math.min(dist,bank.reduce((s,a)=>s+(a[i]!==a[j]),0));
   if(bank.length!==(4*t+3)*2**(n-3)||dist!==2*t+1)throw Error("error budget");
 }
 return [n,fixed,solve(all)];
}
console.log([2,3,4,5].map(check));
```
