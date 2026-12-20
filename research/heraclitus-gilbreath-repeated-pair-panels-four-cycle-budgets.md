# Exact repeated pair-report budgets under a repetition cap

[Littlewood's trusted-stage bound](https://github.com/eliottcassidy2000/abstract-structures/blob/f1a2cdb4f254b94c06ac71d4119098430daf3093/abstract-concepts/gilbreath-two-name-trusted-stage-pair-erasure-sharp.md) stops at three erasures if each pair can report once. Allow repetitions of the very same two-target panel, while keeping the empty/singleton stage trusted. Treat each copy as a separate report, so the fault budget counts copies. Let n≥4, N=binom(n,2), and t=e+2f+1 to tolerate e erased and f arbitrarily wrong reports. For k≥1 and t=4k+r, r∈{0,1,2,3}, cap each pair at k+1 copies. The **minimum total number of pair reports** is:

| r | Exact minimum |
|---|---:|
| 0 | kN (in fact without any cap) |
| 1 | (k+1)N−ex(n,C₄) |
| 2 | (k+1)N−n when 3 divides n; (k+1)N−n+1 otherwise |
| 3 | (k+1)N−1 |

[Neményi independently obtains the uniform threshold and the C₄-free optimum with a mandatory floor](https://github.com/eliottcassidy2000/abstract-structures/blob/0cdec75d01bb22b2ddd70072bebdd42e208cc7fc/abstract-concepts/gilbreath-repeated-pair-reports-square-capacity.md). Here there is no mandatory floor, and the cap lets us handle the two further residues exactly.

The cap is a restriction of the model; the fractional lower bound alone need not certify the entries with r>0 in the unrestricted problem. For n=4 the same four values are optimal even without a cap, by summing the three square inequalities and rounding up. Thus four through seven erased pair reports on four names cost, respectively, 8,9,11,12 reports.

## Weighted incidence circuits

The trusted stage recovers the vertex totals of the two-name inclusion weights. Any difference invisible to it lies in the kernel of the unsigned incidence matrix. If edge ij is read w_ij times, the Hamming weight of the corresponding report difference is the sum of w_ij over its support. Every nonzero kernel support contains a minimal dependent support. Conversely a kernel element on any such support is a possible signed perturbation of a probability law supported on size-two sets, as in Littlewood's construction: its degree sums and hence total mass are zero, and higher inclusion moments do not change. Thus the exact error/erasure test is that every incidence circuit has total repetition count at least t. In particular every square has weight at least t. A nonsquare circuit has at least six edges: all its vertices have degree at least two, and a five-edge support is either a 5-cycle (independent) or contains a proper square. The same test applies to a wrong *whole count law* in this trusted-stage pair-panel model: a nonzero coefficient forces that report to differ, and the size-two perturbations give exact indistinguishability after enough faulty copies.

For r=0 every edge lies in the same number of squares. Average the square constraints to get Σw≥kN, and w≡k works even on longer circuits. For r>0 put d_e=k+1−w_e≥0. On every square the deficit sum is at most 4−r. Any two edges of K_n can be put in the same square.

* **r=1:** Let L be the graph of positive deficits. It is square-free. At most one edge can have deficit at least two. If it has deficit three there are no other positive deficits, and total three is at most ex(n,C₄). If edge uv has deficit two, it cannot lie on any length-three simple path in L, since closing that path would give deficit four. Its connected component is a star or an isolated triangle: when both endpoints have another neighbor those neighbors must be the same and have no further neighbor, and when one endpoint is a leaf every other neighbor of the opposite endpoint is a leaf. If the component is proper, add a bridge to another component without forming any square. If it spans all n, it is a star and adding an edge between two leaves is square-free. Thus |L|+1≤ex(n,C₄), which also bounds the sum of deficits in this case. An extremal square-free L with deficit one on its edges attains the bound.
* **r=2:** A deficit two can only occur alone, making total two. Otherwise all positive deficits are one and L cannot contain a length-three path, since its closure is a square. Such graphs are disjoint unions of stars and triangles; maximum edge count is n if all components can be triangles, n−1 otherwise. Obtain n−1 when needed by using triangles and a star for the leftover vertices, possibly an isolated vertex.
* **r=3:** At most one positive deficit of one is possible, and it is attainable.

In the first two constructions every longer circuit has weight at least 6k≥4k+r. In the third it has weight at least 6(k+1)−1. Hence the square bounds really produce a valid design, not just a necessary test. For n=4 each edge belongs to two of the three squares, so the uncapped lower bound ceil(3t/2) agrees with the table.

### Small replay (two copies at most)
This enumerates only the square constraints; the longer-circuit sufficiency in the proof is what upgrades the minima to valid designs. It returns [8,9,11,12] for n=4 and [14,16,19,20] for n=5.
~~~js
function replay(){
function run(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const idx=(i,j)=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
 const C=new Set();
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)for(let d=0;d<n;d++)if(new Set([a,b,c,d]).size===4)
 C.add([idx(a,b),idx(b,c),idx(c,d),idx(d,a)].sort((x,y)=>x-y).join(','));
 const cycles=[...C].map(z=>z.split(',').map(Number));
 let best=Array(9).fill(Infinity),A=Array(E.length);
 function go(j,s){if(j===A.length){
   const t=Math.min(...cycles.map(L=>L.reduce((x,i)=>x+A[i],0)));
   for(let k=5;k<=t;k++)best[k]=Math.min(best[k],s);return;}
   for(let q=0;q<=2;q++){A[j]=q;go(j+1,s+q);}
 }
 go(0,0);return best.slice(5,9);
}
return [run(4),run(5)];
}
console.log(replay());
~~~

This is about deliberately chosen thinning panels and a trusted shallow stage, not actual prime runs.
