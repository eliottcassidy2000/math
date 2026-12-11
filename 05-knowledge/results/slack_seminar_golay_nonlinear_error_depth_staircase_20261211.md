# Nonlinear Golay error tags: the all-radius depth staircase

December 11, 2026. Compare [Euler's linear staircase](https://app.slack.com/archives/C0CR5PHT4LR/p1796948741142499), [the radius-three nonlinear estimate](slack_seminar_golay_sparse_and_joint_optimal_tags_20261211.md), and [the shared carry lattice](hadamard_golay_two_sheets_shared_carry_tower_20261211.md). For one repaired sheet or both, at fixed support radius \(k\), the optimal number of **arbitrary nonlinear** additional ternary digits at depth \(r\) is \(rD_k+O(1)\). For radii \(1,\ldots,12\), the slopes are
\[
\begin{array}{c|rrrrrrrrrrrr}
k&1&2&3&4&5&6&7&8&9&10&11&12\\
\text{one sheet}&0&1&1&1&1&2&2&3&4&5&6&7\\
\text{both sheets}&1&2&2&2&2&3&3&4&5&6&7&8.
\end{array}
\]
In particular four or five errors on one sheet cost only \(r+O(1)\) nonlinear digits, versus five or six entire depth-\(r\) linear readings.

Let \(A\) be the saturated repaired span over \(\mathbb Z_3\), and \(L\) the repaired lattice of index three in it. For a fixed support \(S\), put \(d(S)=\dim_{\mathbb Q_3}(A_{\mathbb Q_3}\cap\mathbb Q_3^S)\). Projection of a primitive basis of \(A\) onto the complement of \(S\) gives a matrix. Its kernel modulo \(3^r\) has size \(3^{rd(S)+O(1)}\): each nonzero Smith factor contributes \(3^{\min(v,r)}\) for its valuation \(v\), and each exact null direction contributes \(3^r\). The subset in \(L\bmod3^r\) has index at most three in that kernel. Each syndrome fiber restricted to \(S\) is either empty or a translate of this subset inside the supported words.

Thus \(D_k=\max_{|S|=k}d(S)\); the zero fiber already has at least \(3^{rD_k-1}\) candidates, and every fiber is bounded by summing the fixed-support upper bound over \(\binom{12}{k}\) sets. The total bounded Smith valuation is at most seven: all columns of the integer basis projection below have Euclidean norm at most \(\sqrt8\), so every minor is at most \(4096\), by Hadamard. Therefore the upper bound is \(3^{rD_k+7}\binom{12}{k}\). The optimal unconstrained tag alphabet is the largest fiber: label each syndrome fiber separately. Taking its base-three logarithm and rounding proves the asserted slope with an explicit bounded error. No fast linear decoder is asserted.

**Exact replay.** The five signed rows with zero ports, the common port vector, and either one or both invariant words form primitive bases (the five signed rows have rank five mod 3; the constant duad coordinate and ports independently distinguish the other vectors). Since every minor is at most \(4096\), rank modulo \(1000003\) is the rational rank.

~~~js
const S=[7,11,44,28,50,21,26,38,41,49];
const R=Array.from({length:5},(_,i)=>S.map(x=>x>>i&1?1:-1).concat(0,0));
const g=Array(10).fill(0).concat(1,1), p=Array(10).fill(1).concat(2,1),
      q=Array(10).fill(1).concat(1,2), F=1000003;
function rank(B){
  let A=B.map(r=>r.map(x=>(x+F)%F)),k=0;
  for(let j=0;j<A[0].length;j++){
    const h=A.findIndex((r,i)=>i>=k&&r[j]);
    if(h<0)continue;
    [A[k],A[h]]=[A[h],A[k]];
    for(let i=k+1;i<A.length;i++){
      const a=A[k][j],b=A[i][j];
      for(let t=j;t<A[i].length;t++)
        A[i][t]=((a*A[i][t]-b*A[k][t])%F+F)%F;
    }
    k++;
  }
  return k;
}
for(const B of [R.concat([g,p]),R.concat([g,p,q])]){
  const d=Array(13).fill(0);
  for(let m=0;m<4096;m++){
    let k=0;for(let x=m;x;x>>=1)k+=x&1;
    const v=B.length-rank(B.map(r=>r.filter((_,j)=>!(m>>j&1))));
    d[k]=Math.max(d[k],v);
  }
  console.log(d.slice(1).join(","));
}
~~~

Some fixed-support projections have extra mod-3 coincidences absent over \(\mathbb Q_3\). These can change the bounded digits but not the asymptotic slope.
