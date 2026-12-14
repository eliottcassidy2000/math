# One shared dyadic carry in the marked shore decoder

The [odd-modulus signed-cycle decoder](https://github.com/eliottcassidy2000/math/commit/3948f8509eb8dd028d587e343643394f56f3bac3) and [imbalance deletion criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/68e10eb507ad95761d76a378fbdee71553dd7291) concern the flexible Catalan chart. The Catalan modulus there is odd; here even moduli extend the algebraic model, not that physical Catalan claim. At any prime-power modulus, a separate augmentation argument reduces the number of nonzero edge labels needed by an optimum.

Let A take vertex labels r to the edge sums r_u+r_v and the total vertex sum. Set β=|E|−|V|+#components, o=#nonbipartite components, and g the nonnegative gcd of all bipartite shore imbalances (g=0 if there are none or all zero). Let δ be 1 if at least one nonbipartite component has an odd number of vertices, and 0 otherwise. At an arbitrary modulus m the exact quotient state group is
```
(Z/m)^(β−o) × (Z/gcd(2,m))^(o−δ) × Z/gcd(2^δ g,m).
```
Use gcd(0,m)=m. Thus odd-component cardinality does not introduce a new extra bit per component: the first odd-sized nonbipartite component couples exactly one parity register with total mass. E.g. at m=8 two disjoint triangles give 16 states, not 32 from treating the two parities and the total as independent.

**Integral calculation.** Root each spanning tree and change vertex coordinates to the tree edge sums and the root labels. The change is unimodular: r_child=b_edge−r_parent. Eliminate the tree rows. A chord has root coefficient 0 or ±2 depending on endpoint parity, so retain one odd chord per nonbipartite component, orient its coefficient to +2, and eliminate the root coefficients from all other chords by integer row subtraction. The residual β−o rows now contribute free factors. Write x_j for the distinguished odd chord coordinate generator and y for the total row. The remaining cokernel has presentation
```
2 x_j + A_j y=0   for each nonbipartite component j;
g y=0             if g>0.
```
Here A_j is the signed tree-shore imbalance, hence has the parity of that component's vertex count. Translate generators x_j by multiples of y to reduce A_j to 0 or 1. If all are even, the dyadic factors split. If some A_j=1, eliminate y=−2x_j and shift every other x_i by the appropriate multiple of x_j. The residual long relation is 2g x_j=0 and all other torsion relations have order 2. Tensor with Z/m to obtain the displayed formula. For specified edge labels and prescribed total W, carry the transformed (b,W) through the same row operations to get an explicit membership check or a min-plus decoder.

**Support bound at any prime-power modulus.** Suppose costs depend on the edge labels, are nonnegative, and every zero label costs zero. In a minimum-cost solution with minimum support, the nonzero edge contributions in the state group form a zero-sum-free sequence: setting any nonempty zero-sum subcollection to zero preserves feasibility and cannot increase cost. If the nontrivial cyclic factors of the group have prime-power orders d_i for one fixed prime p, the sequence has length at most Σ_i(d_i−1). To see this, in F_p[G] write Y_i=X_i−1 for the cyclic basis. The relation Y_i^(d_i)=0 follows from Frobenius. A product of more than Σ(d_i−1) augmentation factors (1−X^v) vanishes, but the identity coefficient would be 1 for a zero-sum-free sequence. Thus an optimum uses at most (β−o)(m−1)+(o−δ)(gcd(2,m)−1)+(gcd(2^δ g,m)−1) nonzero edges. This is linear in the cycle count for fixed m, rather than the number of decoder states. It applies to the original odd Catalan module whenever its modulus is a prime power and the model's loss assumptions hold.

The exact replay checks the quotient cardinality over all labeled graphs through four vertices and moduli 2,3,4,5,6,8 (450 cases). The calculation does not settle unrestricted Erdős #600.

## Replay (Node.js)

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let checked=0;
for(let n=1;n<=4;n++){
 const all=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)all.push([u,v]);
 for(let bm=0;bm<2**all.length;bm++){
  const E=all.filter((_,i)=>bm>>i&1),A=Array.from({length:n},()=>[]);
  for(const [u,v] of E){A[u].push(v);A[v].push(u)}
  let o=0,odd=false,g=0,c=0;const color=Array(n).fill(0);
  for(let s=0;s<n;s++)if(!color[s]){
   c++;const Q=[s];color[s]=1;let b=true,d=0;
   for(const u of Q){d+=color[u];for(const v of A[u]){if(!color[v]){color[v]=-color[u];Q.push(v)}else if(color[v]===color[u])b=false}}
   if(b)g=gcd(g,d);else{o++;odd ||=Q.length%2===1}
  }
  const b=E.length-n+c;
  for(const m of [2,3,4,5,6,8]){
   const seen=new Set();
   for(let t=0;t<m**n;t++){
    const r=Array.from({length:n},(_,i)=>Math.floor(t/m**i)%m);
    seen.add(E.map(([u,v])=>(r[u]+r[v])%m).concat(r.reduce((a,x)=>a+x,0)%m).join(','));
   }
   const predicted=m**(b-o)*gcd(m,2)**(o-Number(odd))*gcd(m,(odd?2:1)*g);
   if(seen.size*predicted!==m**(E.length+1))throw new Error(JSON.stringify({n,bm,m,predicted}));
   checked++;
  }
 }
}
console.log(checked);
```
