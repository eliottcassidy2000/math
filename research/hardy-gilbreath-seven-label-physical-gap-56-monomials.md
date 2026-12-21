# A larger quantitative gap for the seven-label physical cotree

With total route half-weight one, let C be the [exact seven-label relaxation optimum](https://github.com/eliottcassidy2000/math/blob/32966bbfd030c31f1eda4f050486570f72bc15be/research/riemann-gilbreath-seven-label-exact-tree-relaxation.md) (source commit 32966bbfd030c31f1eda4f050486570f72bc15be). The two winning label hosts are K₍₃,₃,₁₎ and I₃+P₄. The physical coefficient is at most **C−56/30⁶**. This improves [Weil's C−1/40⁶](https://github.com/eliottcassidy2000/math/blob/87e37debf7aa2811e53469ca56815907ea03961e/research/weil-gilbreath-seven-label-physical-cotree-strict-gap.md) by over 300 times in the absolute gap. It still does not prove that the pentagonal prism is optimal.

**If every route weight is at least 1/30.** The cited physical-star argument forces a forest on a leaving star that cannot be in a physical cotree, in either equality host. If it has fewer than three edges, extend it to a three-edge forest. Every three-edge forest of either label host belongs to at least 56 label spanning trees; the small exact enumeration below checks that the minimum is 56 on each host. All 56 or more resulting distinct monomials are missing even from the absolute common-basis upper bound, irrespective of signs. Their total weight is at least 56/30⁶.

**If a route weight is smaller than 1/30.** Put L* equal to the optimal *ungrounded* Laplacian restricted to the unit-orthogonal subspace, and L the corresponding actual Laplacian. In each equality host all optimal weights exceed 1/20, and the optimal weighted maximum degree is less than 1/3: substitute the named optimal weights from the relaxation, using 0<r=√7−2<3/4. Thus ||L*||op<2/3. An off-diagonal entry of L−L* in the ambient full matrix changes in absolute value by more than 1/60, as does its transpose. The Frobenius norm is the same on the unit-orthogonal subspace since this difference kills the constant vector. For A=L*⁻¹ᐟ² L L*⁻¹ᐟ² we have ||A−I||²_F>1/800. At the optimum tr A=6 by the common edge derivative and the fixed sum of weights. If A is singular there is nothing to prove; otherwise expansion of log about 1 gives
```
log det A ≤ −s²/[2(1+s)²],  s=||A−I||_F.
```
Indeed each eigenvalue lies in (0,1+s], and the linear terms sum to zero. Since s>1/29, the right side is <−1/1800. The tree polynomial loses more than C/1801 by eᵘ≥1+u. This is >56/30⁶ since C>1/6100.

**Other hosts.** Rerunning all 39 nonwinner certificates from Riemann's replay with the tighter rational comparison 165/1,000,000 succeeds (replace the old inequality by the one below). That threshold is less than C−56/30⁶. Lower circulation rank does not contribute to the degree-six leading coefficient. These steps exhaust the label-tree relaxation classes and the subsequent physical obstruction at the two winners. There is no assertion about prime blocks.

## Exact checks
```js

function cross(a,b){return Array.from({length:a},(_,i)=>Array.from({length:b},(_,j)=>[i,a+j])).flat();}
const hosts=[[...cross(3,3),...Array.from({length:6},(_,i)=>[i,6])],[...cross(3,4),[3,4],[4,5],[5,6]]];
function choose(v,k,start=0){
 if(!k)return [[]];
 return Array.from({length:v-k-start+1},(_,i)=>i+start).flatMap(i=>choose(v,k-1,i+1).map(x=>[i,...x]));
}
function forest(E,A){
 let p=Array.from({length:7},(_,i)=>i),f=x=>x===p[x]?x:f(p[x]);
 for(let i of A){let [u,v]=E[i];u=f(u);v=f(v);if(u===v)return false;p[u]=v;}return true;
}
for(const E of hosts){
 const T=choose(15,6).filter(A=>forest(E,A)).map(A=>A.reduce((s,i)=>s|(1<<i),0));
 let min=Infinity;
 for(const A of choose(15,3))if(forest(E,A)){
  const a=A.reduce((s,i)=>s|(1<<i),0);
  min=Math.min(min,T.filter(t=>(t&a)===a).length);
 }
 if(min!==56)throw Error("min count");
}
if(56n*6100n*1801n>=30n**6n||
 165n*100000000n*30n**6n+56n*1000000n*100000000n>=16648n*1000000n*30n**6n)
 throw Error("rational margins");

```
For the 39 inherited certificates replace the comparison by `M**6n*1000000n>=165n*6n**6n*Q**5n` inside the original error branch (strict upper bound). The maximum certificate bound is attained by the host missing edges 01,02,03,45,46,56 and is approximately 0.0001649191246645; the replay uses only integer comparisons.
