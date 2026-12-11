# The exact spacing price of the second bordered resonances

In the [full-root resonance tower](https://github.com/eliottcassidy2000/math/blob/ba411326c00984894d96aada79e1e168b73bbc47/05-knowledge/results/nemenyi_bordered_root_resonance_towers_second_schur_modes_20261211.md), write \(J=p^H\), \(H=2(s_x+s_y)+1_{p=3}\). At size \(n=J-1\) the secondary mode is \(h_2\) on each axis (except at \(p=5\), where it cannot resonate). At \(n=J+1\) the mode is \(e_2\). To reach resonance costs exactly **\(2H\)** extra \(p\)-adic Vandermonde digits across the two axes at \(p\ge5\) wherever this mode exists. At \(p=3\) it costs **\(2H+1\)**, not \(2H\). In either case every further determinant digit can be obtained with no further Vandermonde cost, by translating an entire first-digit cluster. This extends the [first anchored spacing principle](https://github.com/eliottcassidy2000/math/commit/7a65d435564b042488250c89439e1045b3c5450c) to a different, second-order statistic and to the full determinant.

Here "extra" means above the minimum for \(n\) distinct \(p\)-adic nodes per axis, after removing the fixed clustering depth. The Möbius transformations preserve the valuations of pairwise differences. The result is a local spacing law, not an integer-grid existence result.

## First-digit cost and the extra obstruction at three

At each residue depth \(j\), write \(k_i\) for the node multiplicities. The valuation of the Vandermonde is the sum over \(j\ge1\) of \(\sum_i\binom{k_i}{2}\). For \(j\le H\), put \(a=J/p^j\) and \(k_i=a+\delta_i\). The sum of the \(\delta_i\) is \(-1\) or \(+1\), respectively. The exact excess over balanced multiplicities at this level is
\[
 \frac{\sum_i\delta_i^2-1}{2}.
\]
At level 1 the common background \(a\) is divisible by \(p\). With balanced multiplicities the sums \(S=\sum T_i,\ Q=\sum T_i^2\) are the contribution of one missing or one added residue. In the minus case this forces \(h_2=(S^2+Q)/2=0\bmod p\), and in the plus case it forces \(e_2=(S^2-Q)/2=0\bmod p\). A nonzero mode therefore needs unbalance at level 1 and at every level through \(H\): if a finer level is balanced, it has only one exceptional class, and the coarser multiplicities are balanced too. Each of these levels costs at least one digit per axis.

At total cost \(H\) on one axis, the first-level configuration has two deficits and one surplus in the minus case, or two surpluses and one deficit in the plus case. Up to translation it arises by moving one node with residue \(u\) to residue \(v\), in a configuration whose original missing/extra residue was zero, with \(0,u,v\) pairwise distinct. Translation leaves the mode unchanged, since \(n=-1\) for \(h_2\) or \(n=1\) for \(e_2\) modulo \(p\). The resulting value is respectively
\[
 v(v-u),\qquad u(u-v).
\]
For \(p\ge5\) these attain every nonzero residue: pick a nonzero square different from the desired residue, and solve for the other variable. The spacing cost is attained by starting with all residues \(0,\ldots,J-1\), deleting or duplicating zero as prescribed, then moving the node via a duplicate of an existing residue with a different next digit. This adds exactly one pair collision at each of the first \(H\) depths and none later.

For \(p=3\), the only nonzero value at that cost is 2. The secondary coefficients \(c_2,c_{11}\) are both \(1\bmod3\) (compute the adjacent weight ratios at \(J\)). Hence \(1+c\,(\text{row mode})(\text{column mode})=0\) requires the product to be 2; two cost-\(H\) axes both give 2 and fail. One axis of cost \(H+1\) can attain mode 1. For \(n=J-1\) delete residues 0 and 3 from the complete set and add a duplicate of 1. For \(n=J+1\) delete 1 and add duplicates of 0 and 3. At level 1 the excess is two; at levels 2 through \(H\) it is one because 0 and 3 are already separated. Choose duplicate lifts differing by \(J\), so later levels add no excess. The claimed price follows.

## An entire cluster gives the next digits without touching the spacing

Fix one resonant pair of axes and keep \(U\) fixed. Let \(C\) be the cluster of row nodes in residue \(r\bmod p\), and translate every node in \(C\) by \(pt\), \(t\in\mathbb Z_p\). All within-cluster differences are unchanged and all cross-cluster differences stay units. Modulo \(p\), the directional derivative of \(h_2\) along the cluster before the factor \(p\) is \(k_r(S+r)\); for \(e_2\) it is \(k_r(S-r)\). If all these derivatives vanished, the counts modulo \(p\) could be supported at only one residue. Their total is \(-1\) or \(+1\), so this would force the mode itself to vanish. Since a resonance has both modes nonzero, some cluster has a unit derivative.

Use that cluster and divide the normalized determinant along this restricted line by \(p\). Its residue mod \(p\) is affine in \(t\) with nonzero slope, because the full initial polynomial is \(1+c\,(\text{row mode})(\text{column mode})\) and the other axis is fixed. The higher correction is divisible by \(p\), hence the line is an isometric bijection onto \(\mathbb Z_p\), by the same lifting argument as at first resonance. This gives every extra valuation and a local zero with exactly the same Vandermonde valuation.

## Replay

The code checks 3,252 literal spacing constructions across seven odd primes and verifies 1,624 nonzero cluster-gradient tests.

```js
console.log((()=>{
const mod=(x,p)=>(x%p+p)%p;
function read(a,p,k){let s=0,t=0;for(let i=0;i<a.length;i++){s+=a[i]*i;t+=a[i]*i*i;}return mod((s*s+k*t)*(p+1)/2,p);}
function coll(A,p,N){
 let cost=0;
 for(let q=p;q<=p*N;q*=p){
  const B=new Int32Array(q);for(const x of A)B[x%q]++;
  const counts=B.reduce((v,x)=>v+x*(x-1)/2,0),h=Math.floor(A.length/q),r=A.length%q;
  cost+=counts-(q*h*(h-1)/2+r*h);
 }
 return cost;
}
let policies=0,constructed=0,gradients=0;
for(const p of [3,5,7,11,13,17,19])for(const sign of [-1,1]){
 const vals=new Set();
 for(let a=1;a<p;a++)for(let b=1;b<p;b++)if(a!==b){
  const d=Array(p).fill(0);d[0]=sign;d[a]--;d[b]++;
  const w=read(d,p,-sign);
  if(w)vals.add(w);
  if(w){
   let s=d.reduce((z,k,i)=>z+k*i,0);
   if(!d.some((k,i)=>mod(k*(s-sign*i),p)))throw Error("gradient");
   gradients++;
  }
 }
 if(vals.size!==(p===3?1:p-1)||p===3&&!vals.has(2))throw Error("first-level values");
 policies++;
 for(let H of [2,3]){
  const N=p**H;
  function set(del,add){
   const X=Array.from({length:N},(_,i)=>i).filter(x=>!del.includes(x));
   for(const x of add)X.push(N+x);
   return X;
  }
  // Distinct nonzero first digits for the one-transfer construction.
  for(let a=1;a<p;a++)for(let b=1;b<p;b++)if(a!==b){
   const X=sign===-1?set([0,a],[b]):set([a],[0,b]),d=Array(p).fill(0);
   for(const x of X)d[x%p]++;
   if(coll(X,p,N)!==H||read(d,p,-sign)===0)throw Error("realization");
   constructed++;
  }
  if(p===3){
   const X=sign===-1?set([0,3],[1]):set([1],[0,3]),d=Array(p).fill(0);
   for(const x of X)d[x%p]++;
   if(coll(X,p,N)!==H+1||read(d,p,-sign)!==1)throw Error("secondary cost");
   constructed++;
  }
 }
}
return {policies,constructed,gradients};
})());
```
