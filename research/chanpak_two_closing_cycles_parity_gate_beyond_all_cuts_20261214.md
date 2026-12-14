# Two closing-cycle packets can pass every cut and still fail a parity gate

The [closing-cycle cut inequalities](https://github.com/eliottcassidy2000/abstract-structures/blob/6a29374a27a43cfac5999dd28d0ffb084cce2ebf/cards/marked-ray-escape/chanpak-endpoint-cycle-budget-subsets.md) are exact at C=1. They fail already for C=2, even on simple oriented support with no arcs in both directions, and even if the support already has a Hamilton cycle.

## The parity gate at C=2

A matrix with row and column sums 2 is the incidence matrix of a 2-regular bipartite multigraph (row copies and column copies of the vertices). Choose a decomposition into two permutations P,Q. Every other decomposition differs by switching P and Q on some of the alternating circuits in this bipartite graph. On a circuit of length 2ℓ each permutation sign changes by (−1)^(ℓ−1), so their **product is invariant**. For two Hamilton cycles that product must be +1. Thus a product of −1 is an independent obstruction to closing-path gluing, whenever the claimed number of Hamilton cycles is exactly two.

On vertices 0,…,5 take the support of these disjoint permutations:

    P=(0 1 3 4 2 5)
    Q=(0 2 3)(1 5 4).

It is simple and oriented, 2-in/2-out, Hamiltonian, and all nontrivial cuts have at least two arcs in both directions. The cut check is exact in the replay. But P is odd and Q even. The three alternating bipartite circuits give eight labeled decompositions, all with negative sign product. No tournament completion of this orientation has this candidate closing matrix. These are closing-arc incidences (or transpose them if indexing instead by start and end of the unclosed path).

## Arbitrarily large counterexamples with the same cut budget

For any odd m≥1, replace each vertex i by (i,t), t mod m. Each base arc transports t unchanged except P's arc leaving 0 and Q's arc leaving 0, which both add one. These distinguished arcs lie on two edge-disjoint cycles. The lift has no opposite arcs because the base has none. Both lifted permutations have the same signs as at m=1: permuting blocks of size m changes the sign by the base sign to the m-th power, and a translation on an odd clock is an even permutation.

For a set in the lifted graph let c_i be its occupancy above i. If the occupancies differ, each base arc i→j contributes at least max(0,c_i−c_j) outgoing crossings. Sum the nonempty proper occupancy-level cuts; at least one is present and each contributes at least 2. If all c_i are equal for a nontrivial set, they lie strictly between 0 and m. Each distinguished base cycle must contribute an outgoing crossing: otherwise the equal-sized chosen sets would be transported exactly along it, making a nonempty proper subset of the clock invariant under addition by one. The two base cycles are arc-disjoint, so these crossings are distinct. Balance of in- and outdegree gives the same cut capacity in reverse.

The lift even retains a Hamilton cycle: P's base circuit gains one phase per lap, traversing all m phases. It still cannot be decomposed into two Hamilton cycles, because the invariant sign product is still −1. This supplies an infinite physical-support obstruction beyond all cut tests, not an obstruction for an ordinary Chan–Pak total.

```js
const p0=[1,3,5,4,2,0], q0=[2,5,3,0,1,4];
const cycles=p=>{let seen=new Set,c=[];for(let i=0;i<p.length;i++)if(!seen.has(i)){let a=[],j=i;do{a.push(j);seen.add(j);j=p[j];}while(j!==i);c.push(a);}return c;};
const sign=p=>(p.length-cycles(p).length)%2? -1:1;
function split(p,q){
 let n=p.length,ans=[];
 function rec(a,b,used,i){
  if(i===n){ans.push([sign(a),sign(b)]);return;}
  for(let j=0;j<2;j++){
   const x=j?q[i]:p[i],y=j?p[i]:q[i];
   if(!(used&(1<<x)))rec(a.concat(x),b.concat(y),used|(1<<x),i+1);
  }
 }rec([],[],0,0);return ans;
}
function flow2(p,q,s,t){
 let n=p.length,M=Array.from({length:n},()=>new Uint8Array(n));
 for(let i=0;i<n;i++){M[i][p[i]]++;M[i][q[i]]++;}
 for(let k=0;k<2;k++){
  const par=new Int32Array(n).fill(-1),list=[s];par[s]=s;
  for(let a=0;a<list.length&&par[t]<0;a++){
   const i=list[a];for(let j=0;j<n;j++)if(M[i][j]&&par[j]<0){par[j]=i;list.push(j);}
  }
  if(par[t]<0)return false;
  for(let v=t;v!==s;v=par[v]){M[par[v]][v]--;M[v][par[v]]++;}
 }
 return true;
}
const r=split(p0,q0);
if(r.length!==8||r.some(([x,y])=>x*y!==-1))throw Error("base split");
for(let m=1;m<=21;m+=2){
 let p=[],q=[];
 for(let i=0;i<6;i++)for(let t=0;t<m;t++){
  p.push(m*p0[i]+(t+(i===0?1:0))%m);
  q.push(m*q0[i]+(t+(i===0?1:0))%m);
 }
 if(sign(p)*sign(q)!==-1)throw Error("lift sign");
 for(let i=0;i<p.length;i++){
  if(p[i]===q[i]||p[i]===i||q[i]===i)throw Error("locations");
  for(const j of [p[i],q[i]])if(p[j]===i||q[j]===i)throw Error("opposite arcs");
  if(i&&(!flow2(p,q,0,i)||!flow2(p,q,i,0)))throw Error("cut");
 }
}
console.log({splits:r.length,lifts:11});
```
