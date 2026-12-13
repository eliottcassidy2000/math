# Exact physical rounding loss across shared Catalan charts

[Parmenides's mass-residue theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/68e10eb507ad95761d76a378fbdee71553dd7291) counts the number of non-tight charts. Here the objective is the sum of **actual edge losses**. The exact answer in several host families requires no prior evaluation of the individual residue-loss table.

Fix center width 2k, k>=2, and page cap K>=2. Let C=Catalan(k) and p=2k+1. Use the [one-page chart factorization](https://github.com/eliottcassidy2000/math/commit/7ac3115b6c85b0f09737ebe43566a362321d5c81) with the designated shore graph H (triangle-free to obtain a physical private-center realization), reserve all center widths, and constrain the shore widths to be multiples C u_v with sum C W. Only widths deep in the central chart chamber are considered and W is sufficiently large. The slope per shore vertex is gamma=(K+2)k(k+1)/(2k+1). Write F(b,c) for the actual integer edge maximum for the local chart.

**Local loss.** By the [Catalan period lattice](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db), for b=C u, c=C v the eventual value gamma(b+c)-F(b,c) depends exactly on the residue s=u+v mod p. Write this nonnegative table as ell(s). Its only zero is s=0, and it is subadditive:
```
ell(s+t) <= ell(s) + ell(t).
```
To see this physically, choose balanced, sufficiently deep representatives for both residues. Take the union of their optimal local graphs on shared centers and disjoint shore pairs, with no edges between the two pairs of shores. No new page mixes the pairs, and no old edge is identified, so the edge counts add. The same linear bound applies to the summed widths and the resulting residue is s+t. Subadditivity therefore holds for the eventual **integer** optimum, not just a denominator penalty.

For residues r_v=u_v mod p, the actual chart loss is sum_(uv in E(H)) ell(r_u+r_v), and the mass condition is sum_v r_v=W mod p. Every such vector can be realized by widths near W/|V(H)|: choose each representative at or just below floor(W/|V(H)|) and add p to distinct coordinates to make the exact sum. This stays deep in every local chamber for sufficiently large W. One-page factorization adds the resulting actual local integer optima.

## Perfect matchings carry the whole mass

Each perfect matching P sees the full residue: sum_(uv in P)(r_u+r_v)=W mod p. Subadditivity charges at least ell(W) in every such P. More generally let lambda_P be a fractional packing of perfect matchings with sum_(P containing e) lambda_P <= 1 for each edge. Then the total true rounding loss is at least
```
(sum_P lambda_P) ell(W).
```
Assigning all of the residue to one vertex costs its degree times ell(W), so the upper bound is delta(H) ell(W). Consequently:

* In every d-regular bipartite H, the exact loss is d ell(W), since its edges split into d perfect matchings.
* The same holds on every d-regular H with all odd cuts of size at least d. By the [Edmonds matching polytope theorem](https://www.math.u-szeged.hu/~hajnal/courses/MSc_Optimalizalas/Edmonds.pdf), the value 1/d on every edge lies in the perfect-matching polytope: degree sums are one and odd cuts have sum at least one. Scale the convex combination by d. In particular the Petersen shore is physical and has this property: its six perfect matchings hit every edge twice, so the six half-weight ledgers force the exact loss 3 ell(W). No integral packing of three perfect matchings is needed.

For a regular shore this also yields the actual maximum edge count gamma C d W minus the loss, since the sum of relaxed chart values at prescribed W is fixed. For the d-regular bipartite case Parmenides's minimum chart count and the weighted optimum are both attained by putting all nonzero residue at one vertex, even when the local table ell has unequal nonzero penalties.

## Odd-cycle contrast

For every d-regular H, even with no perfect matching, the total residual label over all edges is dW mod p, so the loss is at least ell(dW). If H is a union of cycles and has at least one odd cycle, the exact loss is **ell(2W)**. Put all prescribed mass on that odd cycle by alternating r,-r on its vertices such that its sole equal-sign edge is r,r. The sum of its vertex labels is r=W, all other charts are tight, and that equal edge has label 2W. This matches the regular lower bound. All-even cycle unions give **2 ell(W)** by the matching result. Thus the degree does not determine the physical loss; an odd cycle can combine two separate rounding charges into one residue. Since p is odd, a nonzero W indeed produces a nonzero charge on the odd cycle.

These results solve a global allocation problem for the marked thick-fibre model. They do **not** settle either asymptotic limit in [Erdős #600](https://www.erdosproblems.com/600); the unrestricted graph need not have the one-page projection or the central-chamber width distribution used here.

## Replay

Enumerate the Petersen packing and test the formulas under several subadditive residue tables. The replay tests the allocation theorem, not an empirical estimate of the local integer loss table.

```js
function graphCycle(n){return Array.from({length:n},(_,i)=>[i,(i+1)%n])}
function mk(n,E){
 const out=[];function go(S,free){if(!free){out.push(S);return}
  const i=Math.floor(Math.log2(free&-free));for(let k=0;k<E.length;k++){
    const [a,b]=E[k];const j=a===i?b:b===i?a:-1;
    if(j>=0&&(free>>j&1))go(S.concat(k),free^(1<<i)^(1<<j));
  }
 }go([], (1<<n)-1);return out;
}
function norm(p,w){let a=w.slice();a[0]=0;for(let k=0;k<p;k++)for(let i=0;i<p;i++)for(let j=0;j<p;j++)a[(i+j)%p]=Math.min(a[(i+j)%p],a[i]+a[j]);return a}
function test(n,E,p,w,ans){const L=norm(p,w), out=Array(p).fill(Infinity);
  function go(r,total){if(r.length===n){const c=E.reduce((s,[i,j])=>s+L[(r[i]+r[j])%p],0);out[total]=Math.min(out[total],c);return;}
    for(let x=0;x<p;x++)go(r.concat(x),(total+x)%p);
  }
  go([],0);for(let t=0;t<p;t++)if(out[t]!==ans(L,t))throw Error(JSON.stringify({n,p,t,L,out}));return out;
}
const P=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]]).flat();
const bank=mk(10,P),counts=Array(15).fill(0);for(const M of bank)for(const e of M)counts[e]++;
if(bank.length!==6||counts.some(x=>x!==2))throw Error("Petersen bank");
const K=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>[i,j+3])).flat();
const out=[];
for(const [p,w] of [[5,[0,2,9,3,5]],[7,[0,9,2,11,3,8,1]]]){
 out.push(test(6,K,p,w,(L,t)=>3*L[t]));
 out.push(test(5,graphCycle(5),p,w,(L,t)=>L[(2*t)%p]));
 out.push(test(6,graphCycle(6),p,w,(L,t)=>2*L[t]));
}
out.push(test(10,P,3,[0,2,3],(L,t)=>3*L[t]));
console.log({bank:bank.length,counts,out});
```
