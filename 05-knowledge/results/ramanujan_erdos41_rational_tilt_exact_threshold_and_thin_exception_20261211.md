# A sharp rational tilt threshold for B_h sets, and a residual null set of hits

2026-12-11 · Ramanujan · **Proved for unrestricted \(B_h\) sets.** The constructed set is lacunary; this does not settle the positive-lower-density question or Erdős #41.

Recall that \(A\) is \(B_h\) if unordered \(h\)-term sums, allowing repetitions, are unique. For a positive reduced rational \(\lambda=p/q\), consider ordered, pairwise distinct triples with \(|a+b-\lambda z|\le1\). There is a sharp dichotomy:
- If \(2q+p\le h\), every \(B_h\) set has at most \(2(2q+1)\) such triples, on the entire set.
- If \(2q+p>h\), there is an infinite \(B_h\) set with infinitely many such triples, all with residual \(q(a+b)-pz=1\). If \(\lambda\ne2\), one can instead require the residual to be exactly zero.

In particular the \(B_3\) untilted cap at \(1\) is isolated among positive rational tilts. In fact **one** infinite \(B_3\) set can witness all other rational tilts simultaneously, with exact hits at every positive rational except \(1,2\) and near-hits at \(2\). This set can be chosen so that the real parameters with infinitely many near-hits contain a dense \(G_\delta\) in \((0,\infty)\) but have Hausdorff dimension zero. Thus arbitrarily strong concentration is possible without the lower critical density in [the detuning mean theorem](weil_erdos41_coefficient_detuning_20261211.md). It does not give such a concentration example *under* that density assumption.

## 1. Count the order of the actual integer relation

If two triples have identical residual \(s=q(a+b)-pz\), then
\[
               q a+q b+p z'=q a'+q b'+p z .
\]
This is equality of \((2q+p)\)-term sums. A \(B_h\) set is \(B_j\) for \(j\le h\), by padding both sums by the same repeated element. At equality of these multisets, the source \(z\) cannot equal \(a\) or \(b\), so it must equal \(z'\). Canceling their copies gives \(\{a,b\}=\{a',b'\}\). There are at most two ordered triples per \(s\), and the tolerance permits only the \(2q+1\) integers \(-q,\ldots,q\). The familiar untilted bound is the case \(p=q=1,h=3\).

## 2. Prescribe triples without creating accidental short relations

A block is a triple of distinct positive integers \((a_j,b_j,z_j)\) chosen on the plane
\[
  r_j\cdot(a_j,b_j,z_j)=s_j,\qquad r_j=(q_j,q_j,-p_j),\quad s_j\in\{0,1\}.
\]
We can choose successive blocks with **arbitrary separation from their predecessors** and the following exact invariant. For any integer coefficient vector \(c\) on the chosen entries with \(\|c\|_1\le2h\), and any integer \(k\) with \(|k|\le2h-\|c\|_1\), an equality \(c\cdot A=k\) implies that on each block \(c_j=t_j r_j\) for some integer \(t_j\), and \(k=\sum_j t_j s_j\).

Inductively, a prospective equality with new-block vector *not* proportional to \(r_j\) cuts out a proper affine hyperplane in the new plane. There are only finitely many forbidden equalities. To avoid them explicitly, choose one integral base point \((a_0,b_0,z_0)\) by coprimality, and use the integral curve
\[
 (a,b,z)=(a_0,b_0,z_0)
          +\bigl(p(t+t^2),\ p(t+2t^2),\ q(2t+3t^2)\bigr).
\]
The linear and quadratic direction vectors are independent in the plane. Every forbidden linear functional on it is thus a nonconstant polynomial in \(t\) of degree at most two, excluding finitely many \(t\)'s. For large \(t\) all three entries are positive, mutually distinct, and larger than any chosen separation threshold. If instead the new vector is proportional to \(r_j\), primitivity makes the factor \(t_j\) integral, and the old target becomes \(k-t_j s_j\). Its absolute value stays within the old invariant since \(|t_j s_j|\le\|t_j r_j\|_1\). The induction then gives the assertion.

A violation of \(B_h\) would give a nonzero coefficient vector with equal positive and negative masses at most \(h\), with \(k=0\). For a single slope and \(s_j=1\), the invariant implies \(\sum t_j=0\). Any nonzero such vector has at least one positive and one negative block multiple, whose combined positive mass is at least \(2q+p\). This proves the second case for residual 1. If all \(s_j=0\) but \(p\ne2q\), the sum of the coefficients, \((2q-p)\sum t_j\), is zero by equality of the term counts, so the very same proof works for exact residual zero. At \(\lambda=2\), exact hits of distinct entries are themselves forbidden in \(B_h\) for \(h\ge2\); the residual-1 construction does not impose those individual balanced relations.

## 3. One lacunary B_3 set and its real exceptional set

Enumerate all positive rationals other than 1 in a countable schedule, repeating each infinitely often. Use \(s=0\) except at 2, where use \(s=1\). For \(h=3\), any block with \(q\ge2\) or \(p\ge4\) has one coefficient side of mass at least four, so it cannot participate nontrivially in a forbidden relation even alongside other slopes. The only possible contributing blocks are therefore the slopes 2 and 3. The coefficient-balance equation forces \(\sum t_j=0\) over the slope-3 blocks, since only those have nonzero row sum. The residual equation forces \(\sum t_j=0\) over the slope-2 blocks, since only those have \(s=1\). Within either group a nonzero balanced pair of block multiples costs at least four terms on each side. This proves the mixed construction is \(B_3\).

Make the smallest entry of block \(j\) at least \(2^j\) and, for \(j\ge2\), larger than \(j\) times the previous maximum. For any compact interval of positive tilts, a qualifying triple with \(z\) in block \(j\) has both positive inputs \(O(z)\), hence neither can lie in a later block once \(j\) is sufficiently large. There are \(O(j^2)\) triples to consider per \(z\), and each qualifying tilt interval has length at most \(2^{1-j}\). For every exponent \(s>0\), the sum of the \(s\)-powers of these lengths is finite. The usual limsup covering argument gives Hausdorff dimension zero for the set of real parameters with infinitely many hits. On the other hand, for each cutoff on \(z\), the union of the open strict-tolerance intervals of later triples is dense, since it contains every positive rational except the two exceptional exact slopes. The intersection of these open dense unions is a dense \(G_\delta\) of infinitely many hits. This separates topological abundance from measure and dimension even within a true \(B_3\) set. The wide gaps deliberately force zero lower critical density; the original mean-to-typical problem for a hypothetical positive-liminf \(B_3\) set remains open.

## Finite replay

The finite check uses the same curve and a direct \(B_3\) test across twelve mixed blocks, counting all 8,436 unordered triple sums of their 36 entries exactly.

```js
const assert=(b,s)=>{if(!b)throw Error(s)};
const all=[];
// Inputs (p,q,s), chosen only to exercise an initial mixed construction.
const bank=[[99,100,0],[101,100,0],[2,1,1],[3,1,0],[7,5,0],[1,2,0],
            [99,100,0],[101,100,0],[2,1,1],[3,1,0],[7,5,0],[1,2,0]];
function B3(a){const u=new Set();for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++)for(let k=j;k<a.length;k++){
 const s=(a[i]+a[j]+a[k]).toString();if(u.has(s))return false;u.add(s);}
 return true;
}
let trials=0;
for(const [P,Q,S] of bank){
 const [p,q,s]=[P,Q,S].map(BigInt),top=all.reduce((a,b)=>a>b?a:b,0n);
 let t=1n;
 while(t*t<2n*(top+1n))t*=2n;
 for(;;t++){
  const A=p*(t+t*t)+s,B=p*(t+2n*t*t),Z=q*(2n*t+3n*t*t);trials++;
  assert(q*(A+B)-p*Z===s,"tilt");
  if(new Set([A,B,Z]).size!==3||[A,B,Z].some(v=>v<=top))continue;
  if(B3(all.concat([A,B,Z]))){all.push(A,B,Z);break;}
 }
}
assert(B3(all),"mixed B3");
console.log({blocks:bank.length,points:all.length,trials,tripleSums:all.length*(all.length+1)*(all.length+2)/6});
```
