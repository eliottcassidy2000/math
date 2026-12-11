# Erdős #23: Exact apex split and stability of the cyclic cut

**PROVED, restricted graph classes.** Let \(G\) be a finite simple graph of odd girth at least an odd integer \(g\ge3\). Give vertex \(v\) mass \(w_v\ge0\), and charge an uncut edge \(uv\) by \(w_uw_v\). Write \(W=\sum_v w_v\) and \(D(G,w)\) for minimum uncut mass. If deleting one vertex makes \(G\) bipartite, then \(D(G,w)\le W^2/g^2\). This extends to successive gluings of such graphs along single vertices or along existing edges. There is also an exact min-cut reduction for the one-vertex case, and quantitative stability for every graph admitting a map to \(C_g\). In particular this gives the bound of [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23) on these triangle-free graphs, not on all triangle-free graphs.

## Exact split of one odd-cycle apex

Let \(a\) be a vertex whose deletion leaves a bipartite graph \(H\), and choose an arbitrary bipartition of \(H\), called left and right. Replace \(a\) by two terminals \(s,t\). Join \(s\) to its old neighbors on the left and \(t\) to its old neighbors on the right. Retain the original capacities on all edges, using mass \(w_a\) for either terminal in computing its incident capacities. The split graph is bipartite.

In a candidate coloring of \(G\) fix \(a\)'s color to be zero, and XOR each other color with that vertex's side bit in \(H\) (left zero, right one). An edge of \(H\) is monochromatic exactly when its XOR labels differ. Edges from \(a\) now have the same split cost if the labels of \(s,t\) are fixed to one and zero, respectively. The color-label transform is a bijection. Thus \(D(G,w)\) is precisely the minimum \(s\)-\(t\) edge-cut capacity of the split graph, not only bounded by it. This identity works also for arbitrary nonnegative capacities on individual edges.

There is no terminal path when \(G\) is bipartite. Otherwise the shortest terminal path is odd and has length equal to the shortest odd cycle in \(G\): a simple terminal path closes to a simple odd cycle, and any odd cycle must pass through \(a\) with its two neighbors on opposite shores of \(H\). In particular the distance \(L\) is odd and \(L\ge g\). In the terminal component color vertex \(x\) by its distance from \(s\), composed with a walk of length \(L\) from 0 back to 0 in \(C_g\); this walk goes around \(C_g\) once, then alternates on one edge as needed. For distance greater than \(L\) continue the walk by alternating. Edges of the split bipartite graph join consecutive distance layers, so this is a graph homomorphism. Both terminals map to 0 and can be joined back into \(a\); disconnected bipartite components map to an edge separately. If there is no terminal path, the graph is bipartite and maps to an edge directly.

The reduction extends the cut route in the [parallel-path block note](weil_erdos23_rooted_theta_odd_girth_block_gluing_20261211.md): the interior after removing the apex can be an arbitrary bipartite graph, and shared edges can be retained in a recursive decomposition. Gluing \(C_g\)-colorable pieces along one vertex or one edge preserves a \(C_g\) coloring, since a rotation or a reflection aligns the seam of the new piece. Require that its overlap with the already assembled graph is exactly the listed seam. For example, a chain of three pentagons glued along edges, with the two gluing edges disjoint in the middle pentagon, is 2-connected and has vertex-disjoint odd cycles. Neither a global apex nor a cut-vertex decomposition is required there.

## Weighted bound, equality, and stability for a cyclic coloring

Fix any homomorphism \(G\to C_g\) and let \(W_i\) be the mass in class \(i\), indexed cyclically. Let \(c_i\) be the mass of edges between classes \(i\) and \(i+1\). Cutting the path left after deleting one edge of \(C_g\) pulls back to a coloring leaking exactly \(c_i\). Hence
\[
 D\le\min_i c_i\le\min_i W_iW_{i+1}\le\left(\prod_i W_i\right)^{2/g}\le W^2/g^2.
\]
If all existing vertices have positive mass and \(W>0\), equality forces the \(W_i\) to be equal and every adjacent pair of classes to be completely joined. Conversely for a complete cyclic blow-up, the optimal cut can be taken constant on each class: with all other classes fixed, the objective is linear in the mass of that class assigned color zero, so one endpoint is at least as good. Do this once for each class, starting with an optimal cut. The optimum is then \(\min_i W_iW_{i+1}\), since every two-coloring of the cycle leaves some edge uncut and every single chosen edge is attainable. This proves the equality classification in the stated class.

For a quantitative version suppose \(D\ge(1-\varepsilon)W^2/g^2\), \(0\le\varepsilon<1\), and put \(L_\varepsilon=-\log(1-\varepsilon)\). For \(x_i=gW_i/W\) and \(y_i=\log x_i\), each \(b_i=y_i+y_{i+1}+L_\varepsilon\) is nonnegative and \(\sum_i b_i\le g L_\varepsilon\) by AM–GM. On the odd cycle
\[
 2y_i+L_\varepsilon=\sum_{j=0}^{g-1}(-1)^j b_{i+j}.
\]
It follows that **every class** satisfies
\[
 (1-\varepsilon)^{(g+1)/2}\le \frac{gW_i}{W}\le(1-\varepsilon)^{-(g-1)/2}.
\]
In particular each class mass is within \(O_g(\varepsilon)W\) of \(W/g\), not merely \(O_g(\sqrt\varepsilon)W\). Both first-order coefficients in the log form are sharp even on complete blow-ups. Start with one \(b_i=g\eta\) and all other \(b_j=0\); solve the displayed odd-cycle inverse with \(L_\varepsilon\) replaced by \(\eta\). This gives \(\sum y_i=0\); renormalize all \(e^{y_i}\) by their mean, which is \(1+O_g(\eta^2)\). Then the minimum product of normalized adjacent masses is \(1-\eta+O_g(\eta^2)\), and the extreme log masses are \(-(g+1)\eta/2+O_g(\eta^2)\) and \((g-1)\eta/2+O_g(\eta^2)\). The equality for the cut of a complete blow-up was shown above.

Also the total missing mass \(M=\sum_i(W_iW_{i+1}-c_i)\) is \(O_g(\varepsilon)W^2\), with an explicit finite expression. Write \(P_i=W_i/W=1/g+e_i\); then \(\sum_i P_iP_{i+1}=1/g+\sum_i e_ie_{i+1}\), and \(\sum_i e_i^2\) bounds the last sum by \(2ab\le a^2+b^2\). The class bound gives
\[
 \frac{M}{W^2}\le\frac{\varepsilon}{g}+
   \frac{1}{g}\max\{1-(1-\varepsilon)^{(g+1)/2},\,
      (1-\varepsilon)^{-(g-1)/2}-1\}^2.
\]
Conversely \(D\ge \min_i W_iW_{i+1}-M\) by comparing with the completed cyclic blow-up. So balancing the class masses and filling the seams are sufficient as well as quantitatively necessary near equality for a fixed odd \(g\).

**Scope check.** A map onto the shortest odd cycle is a genuine restriction, not an inference from odd girth alone. See [Obstructions for Homomorphisms to Odd Cycles in Series-Parallel Graphs](https://doi.org/10.1002/jgt.70114) for counterexamples even in that setting. The exact split is an explicit parity/min-cut argument for the vertex-transversal case, rather than a purported general odd-cycle homomorphism theorem.

## Exact replay

All \(2^{15}=32{,}768\) labeled graphs with an arbitrary \(3\)-by-\(3\) bipartite interior and one external apex are tested with integer masses. The test independently enumerates cuts in the original and split networks, validates maps and verifies the class inequalities by integer powers. It also checks six balanced cycles and their shared-edge extensions.

```js
const cost=(edges,w,m)=>edges.reduce((a,[i,j])=>a+((((m>>i)^(m>>j))&1)?0:w[i]*w[j]),0);
const minOrig=(E,w)=>{let a=Infinity;for(let m=0;m<1<<(w.length-1);m++)a=Math.min(a,cost(E,w,m));return a;};
function split(E,w){
 const n=w.length-1,s=n,t=n+1,F=E.map(([i,j])=>j!==n?[i,j]:[i,i<3?s:t]);
 let b=Infinity;
 for(let m=0;m<1<<n;m++)b=Math.min(b,F.reduce((a,[i,j])=>a+((((((m|(1<<s))>>i)^((m|(1<<s))>>j)))&1)?w[i]*w[Math.min(j,n)]:0),0));
 const D=Array(n+2).fill(-1),Q=[s];D[s]=0;
 for(const v of Q)for(const [i,j] of F){const u=i===v?j:j===v?i:-1;if(u>=0&&D[u]<0){D[u]=D[v]+1;Q.push(u);}}
 return [b,D[t],D];
}
const P=[];for(let i=0;i<3;i++)for(let j=3;j<6;j++)P.push([i,j]);for(let i=0;i<6;i++)P.push([i,6]);
let cuts=0,maps=0,equalities=0,stability=0;const w=[2,3,5,7,11,13,17],W=w.reduce((a,b)=>a+b);
for(let m=0;m<1<<P.length;m++){
 const E=P.filter((_,i)=>(m>>i)&1),opt=minOrig(E,w);
 const [best,g,D]=split(E,w);if(best!==opt)throw Error("mincut");cuts++;
 if(g<0){if(opt)throw Error("bipartite");continue;}
 if(g%2!==1||g*g*opt>W*W)throw Error("sharp bound");
 const f=D.slice(0,6).map((d,i)=>d<0?i<3?0:1:d<g?d:(d-g)%2);f.push(0);
 if(E.some(([i,j])=>![1,g-1].includes(Math.abs(f[i]-f[j]))))throw Error("cycle map");
 const A=Array(g).fill(0);w.forEach((v,j)=>A[f[j]]+=v);
 const X=A.map(v=>BigInt(g*v)), B=BigInt(W), N=BigInt(g*g*opt),U=B*B;
 for(const x of X)if(x*x*U**BigInt(g+1)<B*B*N**BigInt(g+1)||x*x*N**BigInt(g-1)>B*B*U**BigInt(g-1))throw Error("mass stability");
 maps++;stability+=g;
}
for(const g of [3,5,7,9,11,13]){
 const E=Array.from({length:g},(_,i)=>[i,(i+1)%g]),w=Array(g).fill(1);
 if(minOrig(E,w)!==1)throw Error("equal cycle");
 const F=E.concat([[1,g],...Array.from({length:g-3},(_,i)=>[g+i,g+i+1]),[2*g-3,0]]);
 const f=Array.from({length:2*g-2},(_,i)=>i<g?i:i-g+2);
 if(F.some(([i,j])=>![1,g-1].includes(Math.abs(f[i]-f[j]))))throw Error("shared edge");
 equalities++;
}
console.log({cuts,maps,stability,equalities});
```

Output: `cuts=32768, maps=21433, stability=67719, equalities=6`.
