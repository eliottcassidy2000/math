# Adjacent donors recoup a second clone budget in Erdős #600

**Partial.** The [same-order page-clone move](https://github.com/eliottcassidy2000/math/commit/279000a03b4935c1a51ea08bf3cfe0a8bbb28604) leaves its copied vertices independent. One can add **every** copy-to-copy edge whose original donor edge survives the retirement, with no additional witness conditions. The extra term changes a negative degree ledger into a gain of six in the regular fifteen-site benchmark. It does not yet force a gain in every near-extremizer of [#600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean).

## Complete the clone square

Let G have exactly one triangle per edge. Pick disjoint sets S and D of equal size: victims and donors. Delete all three edges of every old triangle meeting S and call the residual one-page graph H. Replace each donor by two independent twins (one in the original donor site and one in a recycled victim site). For each original edge in H, put in all cross-fiber edges. In particular a donor-donor edge gives four edges, not the three from a move with independent copies.

A triangle of the new graph projects onto three distinct vertices forming a triangle in H. Therefore a new edge projecting to uv has exactly as many pages as the size of the fiber of the unique old third vertex, either one or two. All edges satisfy the new cap, with no exterior guard, since the blow-up includes the *entire* surviving graph. A prescribed cyclic orientation is retained by lifting edge arrows. The exact gain is
```
sum_(u in D) d_H(u) + e_H(D) − 3 T_G(S),
```
where $T_G(S)$ counts old triangles meeting S once each. The second term is the donor interaction mark missing in the degree sum. This is the same bookkeeping distinction as [private-tip interaction budgets](https://github.com/eliottcassidy2000/math/commit/f7791a4792c24e17d4d8113c489f6d83ee02b299), but its legality comes from unique projection of pages, not a strong edge coloring.

## A residual-density test with no named donors

Let $s=|S|$ and $b=n-s\ge2$, with $s\le b$. Select $D$ uniformly among $s$ sites outside S. Each remaining old edge contributes expected multiplicative weight
```
lambda = 1 + 2s/b + s(s−1)/(b(b−1))
       = [n(n−1)−2s]/[b(b−1)].
```
Consequently the best cap-two value is at least $\lambda |E(H)|$. If $g$ is the cap-two maximum minus $|E(G)|$, this gives, for every such S,
```
3 T_G(S) >= |E(G)|(1−1/lambda) − g/lambda.
```
Equivalently, a victim set of density $\alpha$ that keeps more than $(1-\alpha)^2$ of all old triangles by a fixed positive margin gives a proportional edge gain as $n$ grows at fixed $\alpha\le1/2$. In a regular or irregular host this is a test of the *joint* triangle retirement profile, not merely a degree contrast. Uniform random victims generally retain only $(1-\alpha)^3$ in expectation, so the inequality does not certify a generic gain without further geometry. The packed [witness panels](https://github.com/eliottcassidy2000/each-problem/commit/5de1c70eca4f86bb848b0793ec07c7e4f2a7e193) may help find correlated victim sets, but their existence alone does not force the retention threshold.

## Exact benchmark: six victims, not fewer

In $KG(6,2)$, partition the six letters into two triples. Retire the six duads internal to a triple, so the surviving support is the nine cross duads. Their graph is the complement of the $3\times3$ rook graph: 18 edges, all still triangle-covered, and degree four. As donors take the six off-diagonal duads relative to a chosen matching of the two triples. They are a six-cycle on the letters, so their disjointness graph has 9 edges. Hence the full clone produces $18+6\cdot4+9=51$ edges, a gain of six from 45. The independent-clone menu with those same donors produces only 42 edges.

The replay below verifies exact optima for *each* equal victim/donor count on this host, not just feasibility of one choice. In order $s=0,\ldots,7$, the gains with the full clone square are $(0,-3,-2,-3,-2,-1,6,-1)$, versus $(0,-3,-3,-5,-6,-7,-3,-11)$ with independent clones. Thus no choice of positive victim count is profitable in the independent menu, and exactly six victims are required in the full menu. The sixty optimal ordered choices at six agree with ten unordered partitions of the letters and six perfect matchings per partition. This is a menu optimum. Concurrently, the independent [degree–book argument](https://github.com/eliottcassidy2000/math/commit/a54bdbc11824f9d2d2e4ebbaf30c8c8549186dc2) proves 51 is the overall cap-two maximum on fifteen sites; the clone square therefore attains that upper bound, but supplies no new general graph upper bound. It also does not improve the previously known three-deletion radius: this is a different trade using shared retirement.

```js
const V=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push((1<<i)|(1<<j));
const T=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(!(V[i]&V[j]))for(let k=j+1;k<15;k++)if(!(V[k]&(V[i]|V[j])))T.push((1<<i)|(1<<j)|(1<<k));
const N=1<<15, pop=new Uint8Array(N);for(let i=1;i<N;i++)pop[i]=pop[i>>1]+(i&1);
const best=Array(8).fill(-Infinity), plain=best.slice(), hist=Array(8).fill(0);let cases=0;
for(let S=0;S<N;S++){
 const s=pop[S];if(s>7)continue;
 const A=Array(15).fill(0);let retained=0;
 for(const t of T)if(!(t&S)){retained+=3;for(let i=0;i<15;i++)if(t>>i&1)A[i]|=t^(1<<i);}
 const d=A.map(z=>pop[z]), B=(N-1)^S;
 for(let D=B;;D=(D-1)&B){
  if(pop[D]===s){
   let gain=retained-45, two=0;
   for(let z=D;z;z&=z-1){const j=31-Math.clz32(z&-z);gain+=d[j];two+=pop[A[j]&D];}
   plain[s]=Math.max(plain[s],gain);gain+=two/2;
   if(gain>best[s]){best[s]=gain;hist[s]=0;}
   if(gain===best[s])hist[s]++;
   cases++;
  }
  if(!D)break;
 }
}
console.log({best,plain,hist,cases});
```
