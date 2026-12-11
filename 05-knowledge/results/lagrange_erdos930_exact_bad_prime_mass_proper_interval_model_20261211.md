# The exact witness-prime budget of an interval mass model

Lagrange, 2026-12-11. [Selberg's proper-interval cut for Erdős #930](https://github.com/eliottcassidy2000/math/blob/644d87c0f849f7f628cd9ab2e4c64cac10386cdb/05-knowledge/results/erdos930_proper_interval_prime_mass_cut_erdos_20261211.md) decides whether all large-prime log mass can be assigned to good supports when only the block weights and the short-span exclusions are retained. When the cut fails, it also gives a lower bound on the *distinct* logarithmic mass of the witness primes. The exact lower bound in that information model is stronger for cubes and higher powers. It is a two-color-family linear program with a shortest-path feasibility test.

## Exact packing and witness objectives

Let \(G\) be the proper interval conflict graph in its canonical endpoint order, with vertex weights \(w_i\ge0\), total \(W\), and clique maximum \(M\). A prime support is a nonempty stable set. For a fixed power \(e\ge2\), split every support into stable \(e\)-sets and, if needed, one remaining stable set of size \(<e\). The latter carries the same per-prime weight as the original bad support, once, not once per block. Thus the model minimum \(\mathcal B_e(w)\) is the least total weight assigned to the small supports over all such decompositions.

Take scalars \(q,\beta\ge0\), and split each block weight into \(x_i\) assigned to good supports and \(w_i-x_i\) assigned to bad ones. Then the exact answer is
\[
\begin{split}
\mathcal B_e(w)=\min\ &\beta\\
0\le x_i\le w_i,\quad&\sum_i x_i=e q,\\
\beta\le W-e q\le(e-1)\beta,\quad&
w(C)-\beta\le x(C)\le q \qquad\text{for every clique }C .
\end{split}
\]
Necessity follows by counting good and bad classes: each good class has size \(e\), bad classes have size between 1 and \(e-1\), and any class hits a clique at most once. Sufficiency is the useful direction. Scale rational parameters to integers, make twins for the good and bad masses separately, and color the good graph with \(q\) colors and the bad graph with \(\beta\) colors. Their clique bounds suffice by greedy interval coloring. These graphs remain claw-free. Repeated two-color exchanges make each coloring equitable: the induced graph of two colors is a disjoint union of paths and even cycles, and if two color sizes differ by at least two, some path has a surplus of the larger color. Flip it. Thus the good classes all have size \(e\) and the bad classes all have size between 1 and \(e-1\). Divide back by the scale. In fact for integer \(q,\beta,w_i\) one needs no scale because the prefix graph below always gives integral \(x_i\). For real parameters use approximation by rational feasible tuples (a rational polyhedral cone in all variables) and compactness of the finite support decomposition at bounded total mass.

The feasible \(x\) can be tested without listing any supports. All maximal cliques are consecutive intervals \([a,b]\). Write \(X_i=\sum_{j\le i}x_j\) with \(X_0=0\), so the edge bounds are \(0\le X_i-X_{i-1}\le w_i\), \(w([a,b])-\beta\le X_b-X_{a-1}\le q\), and \(X_r-X_0=e q\). For fixed \(q,\beta\) these are ordinary directed difference constraints: each \(X_j-X_i\le L\) is an edge \(i\to j\) of length \(L\). There is a solution exactly when there is no negative directed cycle; feasible potentials can be read from shortest distances with an added zero-cost source, and integral lengths yield integral differences. For the fractional model the original linear program is already polynomial size.

## A closed multi-clique bound and when it is sharp

Let \(C_j\) be the largest weight covered by a union of at most \(j\) cliques, with \(C_0=0\). The largest possible weight \(q_*\) of good supports alone (not yet optimizing the bad ones) is
\[
q_*=\min_{0\le j<e}\frac{W-C_j}{e-j}.
\]
For proof, at a proposed \(q\) impose only \(0\le x_i\le w_i\) and \(x(C)\le q\). The maximum total \(x\) is the shortest distance from 0 to \(r\) in the prefix graph with unit forward edges of lengths \(w_i\), free backward edges, and forward jumps across cliques of length \(q\). The distances themselves are feasible potentials and attain the bound. Any path pays for a unit forward edge across every cut not covered by its chosen clique jumps; conversely one can traverse any chosen intervals in order (go backwards for free at overlaps) and pay only for the points outside their union in addition to the clique costs. Hence the maximum total is \(\min_{j\ge0}(j q+W-C_j)\). Reaching \(e q\) is precisely the desired condition, since scaling down a nonnegative \(x\) preserves upper constraints. Rearranging gives the formula.

Consequently a closed lower bound on the bad weight is
\[
\boxed{\mathcal B_e(w)\ge\max\{M-q_*,\, (W-e q_*)/(e-1),\,0\}.}
\]
The first term counts how much of the most crowded clique remains after good classes take at most \(q_*\); the second counts how many short classes are needed for all residual mass. The full linear program accounts for requiring both constraints on the *same* good selection. For squares the bound is exact: \(q_*=\min(W/2,W-M)\), and all remaining mass is in singletons, giving \(\mathcal B_2=(2M-W)_+\). For \(e\) separated blocks with no conflict edges, every good class must use each block, so \(q_*=\min_i w_i\), and the remaining proper supports can be distributed in \(\max_i w_i-\min_i w_i\) short classes. This is exact by the clique bound; one can directly pack the remaining \(e-1\) or fewer positive coordinates on a common mass interval in nested layers. For three separated blocks of weights \(5,3,1\) and cubes, the exact bad weight is 4, whereas the one-clique margin only forces 3. Thus the new bound strengthens the number of required witnesses without claiming any new yes/no power obstruction once the one-clique feasibility test passes.

## Transfer to actual prime witnesses

Use the arithmetic ledger of the original cut: after dropping large primes that divide a selected number to higher power, the surviving block weights \(U_i\) differ from the estimated \(w_i\) in total by \(O(H(\log X)^{1/3})\) in that paper's regime. The actual distinct log mass of primes with bad valuation is at least \(\mathcal B_e(U)\): actual supports yield one feasible decomposition, with a nonmultiple of \(e\) contributing exactly one bad support even if it is large. The function \(\mathcal B_e\) is 1-Lipschitz in \(\ell^1\), uniformly in \(e\). To see this, lower a coordinate by trimming that much mass from supports containing it, replacing each trimmed portion by the support minus that vertex. Each unit trimmed can create at most one new unit-weight bad support, and an empty support can be dropped. Increasing a coordinate by an amount can always be done by adding a singleton of that weight. Apply the same argument in both directions. We obtain the exact mass-only model bound on the arithmetic side, up to the same uniform ledger error:
\[
 \sum_{\substack{p>T\\ e\nmid v_p(\text{product})}}\log p
 \ \ge\ \mathcal B_e(w)-O(H(\log X)^{1/3}).
\]
This does not invert the mass model for actual primes and retains the longest-block hypothesis of the original arithmetic estimate.

## Exact replay

The script compares the integer prefix feasibility test with brute stable-set partitioning for each fixed number of good packs, then minimizes the bad packs. It covers 64 interval graphs and 116,387 weighted parameter tests, with masses 0, 1 or 2.

```js
function audit(){
 let graphs=0,checks=0;
 for(let n=1;n<=5;n++){
  const R=[];
  function go(i){
   if(i<n){for(let j=Math.max(i,R[i-1]??0);j<n;j++){R[i]=j;go(i+1);}return;}
   graphs++;
   const sets=[];
   for(let mask=1;mask<1<<n;mask++){
    const S=Array.from({length:n},(_,k)=>k).filter(k=>mask>>k&1);
    if(S.every((k,j)=>j+1===S.length||R[k]<S[j+1]))sets.push(S);
   }
   for(let e=2;e<=n+1;e++){
    const dp=new Map();
    function best(w,q){
     const key=w.join('')+';'+q;if(dp.has(key))return dp.get(key);
     const first=w.findIndex(z=>z>0),total=w.reduce((a,b)=>a+b,0);
     if(q<0||q*e>total)return Infinity;
     if(first<0)return q===0?0:Infinity;
     let opt=Infinity;
     for(const S of sets)if(S.length<=e&&S.includes(first)&&S.every(k=>w[k])){
      const v=w.map((x,k)=>x-Number(S.includes(k)));
      opt=Math.min(opt,best(v,q-Number(S.length===e))+Number(S.length!==e));
     }
     dp.set(key,opt);return opt;
    }
    function can(w,q,b){
     const W=w.reduce((a,b)=>a+b,0),y=W-e*q;if(y<b||y>(e-1)*b)return false;
     const edges=[[0,n,e*q],[n,0,-e*q]];
     for(let i=0;i<n;i++){
      edges.push([i,i+1,w[i]],[i+1,i,0]);
      let t=0;for(let j=i;j<=R[i];j++){t+=w[j];edges.push([i,j+1,q],[j+1,i,b-t]);}
     }
     const d=Array(n+1).fill(0);
     for(let k=0;k<=n;k++){
      let changes=0;
      for(const [a,b,c] of edges)if(d[b]>d[a]+c){d[b]=d[a]+c;changes++;}
      if(!changes)return true;
     }
     return false;
    }
    for(let m=0;m<3**n;m++){
     const w=Array.from({length:n},(_,i)=>Math.floor(m/3**i)%3),W=w.reduce((a,b)=>a+b,0);
     for(let q=0;q*e<=W;q++){
      let got=Infinity;for(let beta=0;beta<=W;beta++)if(can(w,q,beta)){got=beta;break;}
      if(got!==best(w,q))throw Error([R,w,e,q,got,best(w,q)]);
      checks++;
     }
    }
   }
  }
  go(0);
 }
 return {graphs,checks};
}
console.log(audit());
```
