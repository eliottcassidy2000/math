# The Paley card reads rational 4-torsion in every genus

Continue [the hyperelliptic Paley tensor](hadamard_hyperelliptic_paley_even_tensor_and_fourfold_double_20261212.md) and the [quartet trace/mod-8 bridge](euler_paley_quartet_trace_mod8_joint_deck_20261212.md). For an even Paley card the tensor reads the trace. The actual signed arc or edge matrix reads a different invariant: **exactly which labeled rational two-torsion classes of its Jacobian can be halved**. This works in every genus, both for Paley tournaments and for Paley graphs, and the two families have different limiting 4-rank laws.

## A root-free matrix

Let \(a_1,\ldots,a_n\) be distinct elements of \(\mathbb F_q\), \(n=2g+2\). Put \(\eta(x)=0,1\) according as \(x\ne0\) is a square or nonsquare, and \(\epsilon=\eta(-1)\). Give A off-diagonal entries \(A_{ij}=\eta(a_j-a_i)\), and choose its diagonal so that \(A\mathbf1=0\). This is just the labeled Paley card, using 1 for a negative comparison. With \(\epsilon=0\) it is a graph, and with \(\epsilon=1\) it is the reverse convention of the Paley arcs.

Take
\[
 V=\{x\in\mathbb F_2^n:\mathbf1^\top x=0\}/\langle\mathbf1\rangle,\qquad
 B([u],[v])=u^\top A^\top v .
\]
The formula is independent of representatives because \(A\mathbf1=0\) and \(A^\top\mathbf1=\epsilon\mathbf1\), the latter following from \(A+A^\top=\epsilon(J+I)\), where J is the all-ones matrix. The symmetric part of B is \(\epsilon\) times the standard nondegenerate alternating form on V induced by the dot product. A class of an even branch subset in V is the corresponding labeled two-torsion class in the Jacobian of \(y^2=\prod_i(x-a_i)\). It lies in \(2\,\operatorname{Jac}(\mathbb F_q)\) **if and only if it is in the right radical of \(B\)**.

To prove the claim, send any one branch point \(a_b\) to infinity. With \(u=1/(x-a_b)\), the odd model after rescaling has monic roots \(r_j=c/(a_j-a_b)\), \(j\ne b\), where \(c=\prod_{j\ne b}(a_b-a_j)\): explicitly the first new polynomial is \(\prod_{j\ne b}(1+(a_b-a_j)u)\), then make the coordinate \(cu\) and multiply the new y-coordinate by \(c^g\). For an odd monic split model, the standard [Poonen–Schaefer description of explicit Kummer descent](https://math.mit.edu/~poonen/papers/descent.pdf) sends \([W_j-\infty]\) in coordinate i to the square class \(r_j-r_i\) for \(i\ne j\). The diagonal class is the product of the other classes, by the norm-one condition; equivalently it is the square class obtained using a local parameter at \(W_i\). The kernel of this Kummer map is exactly the subgroup of doubles. The branch classes generate the two-torsion with the sole relation that their sum is zero, which gives the coordinate vectors \(e_j+e_b\) in V.

For \(i,j\ne b\), \(i\ne j\),
\[
 \eta(r_j-r_i)
  = A_{ij}+A_{bi}+A_{bj}+\sum_{k\ne b}A_{bk}.
\]
Indeed the difference equals \(c(a_i-a_j)/((a_j-a_b)(a_i-a_b))\) and \(\eta(c)=\epsilon+\sum_{k\ne b}A_{bk}\). This is exactly \((e_i+e_b)^\top A^\top(e_j+e_b)\), because \(A_{ji}=A_{ij}+\epsilon\) and \(A_{ib}=A_{bi}+\epsilon\). Diagonal entries are forced by the relation that the sum of the \(e_j+e_b\) vanishes in V, just as row sums are zero in the odd Kummer matrix. That proves the claim with all labels, without choosing a final root or losing the companion classes. The dimension \(R=\dim\operatorname{rad}_{\rm right}(B)\) is the 4-rank (the number of cyclic factors in the rational 2-primary group with order divisible by four). On the tournament side the radical is totally isotropic for the nondegenerate symmetrization, so \(R\le g\).

## A six-card shortcut and a full-polynomial collision

For six branch points every nonzero class has a unique representative pair i,j. Let \(s_i\) be the parity of row i on the four outside vertices. The class halves exactly in either of these cases:
* rows i,j coincide on the outside and \(s_i=1\);
* rows i,j are complementary there and \(s_i=0\).

Indeed \(A^\top(e_i+e_j)\) must be constant. Its value at i and j is \(1+s_i\) and \(1+s_j\) in the tournament convention, whereas its outside entries are the pairwise row XORs. Thus counting the qualifying pairs gives \(2^R-1\). The qualitative conditions are invariant under exchanging the two marked vertices. (On a graph the inside values are \(s_i,s_j\) instead.)

Over \(\mathbb F_{23}\) take cards \(\{0,1,2,3,5,14\}\) and \(\{0,1,2,3,5,21\}\). Both have **the same full Frobenius characteristic polynomial** \(X^4-18X^2+529\), so both have Jacobian order 512 and identical curve point counts at every extension. Their rational 4-ranks are nevertheless 1 and 2, respectively. This is stronger than equality of their first traces: no amount of extension point counting recovers the missing marking. The replay uses actual counts over the base and its quadratic extension.

## Exact random-card law and growing genus

On uniformly random labeled abstract cards, \(B\) is uniform among the bilinear forms with \(B+B^\top=\epsilon\omega\) for fixed symplectic \(\omega\). Indeed differences between orientations or graph bits give all symmetric \(n\)-by-\(n\) matrices killing \(\mathbf1\) (off-diagonal bits free, diagonals determined). Their restrictions surject onto the symmetric forms on V: lift a form to the even hyperplane with \(\mathbf1\) in its radical and extend to the full space preserving that radical. All fibers have the same size.

Write \(d=2g\), and let \({R\brack k}_2\) count the k-subspaces of a radical of dimension R. A fixed k-subspace W can be in the radical only if it is isotropic when \(\epsilon=1\), and is unrestricted when \(\epsilon=0\). The feasible constraint has codimension \(kd-k(k-1)/2\) in the symmetric translation space: differences preserving W in the radical are symmetric forms on the quotient by W. Therefore the exact Gaussian-binomial moments are
\[
 M_k=\mathbb E{R\brack k}_2
 =2^{-kd+k(k-1)/2}
 \begin{cases}
 \displaystyle\prod_{i=0}^{k-1}\frac{2^{d-i}-2^i}{2^k-2^i},
   &\epsilon=1,\ k\le g,\\
 0,&\epsilon=1,\ k>g,\\
 {d\brack k}_2,&\epsilon=0 .
 \end{cases}
\]
The isotropic product counts successive independent vectors in the perpendicular of the previous span. The exact mass at h comes from the subspace Möbius inversion
\[
 \Pr(R=h)=\sum_{k\ge h}(-1)^{k-h}2^{\binom{k-h}{2}}{k\brack h}_2 M_k.
\]
For genus two the tournament proportions for R=0,1,2 are \(38,75,15\) over 128; the graph counts for R=0,1,2,3,4 are \(448,420,140,15,1\) over 1024.

Actual uniformly sampled ordered Paley cards have a pattern measure within \(O(n2^n/\sqrt q)\) in total variation of the independent graph/tournament deck when this bound is small. In fact for fixed i preceding distinct sites, expand the sign constraints at the next site by \(\prod (1\pm\chi(x-a_j))/2^i\). Weil bounds on the squarefree products show every target pattern has \(q/2^i+O(i\sqrt q)\) extensions, uniformly in the sites; removing repeated sites costs at most i. The relative errors accumulated through n sites sum to \(O(n2^n/\sqrt q)\). This proves the same rank laws asymptotically for fixed genus and also for growing genus when \(n\le (1/2-\delta)\log_2 q\) for fixed \(\delta>0\).

As \(g\to\infty\) the tournament moments tend to \(1/|\mathrm{GL}_k(\mathbb F_2)|\), the same limiting moments as a uniform unrestricted square binary matrix. The graph moments tend to \(2^{k(k-1)/2}/|\mathrm{GL}_k(\mathbb F_2)|\). Inversion is dominated by a summable bound, at worst \(O_h(2^{-k})\), using these limiting moments as upper bounds on the finite moments, and the explicit Gaussian binomial. Thus with \(Q_h=\prod_{i=1}^h(1-2^{-i})\), the limiting probabilities are
\[
 \Pr_{\rm tourn}(R=h)=2^{-h^2}Q_\infty/Q_h^2,\qquad
 \Pr_{\rm graph}(R=h)=2^{-h(h+1)/2}Q_h^{-1}
     \prod_{i\ge1}(1-2^{-(2i-1)}).
\]
For the first expression, counting linear maps of rank \(d-h\) yields the usual square-matrix limit with the same limiting moments. For the second, substitution in inversion leaves the common series \(\sum_{j\ge0}(-1)^j2^{-j}/Q_j=\prod_{i\ge1}(1+2^{-i})^{-1}\), by expansion as a geometric Euler product; its inverse-product expression equals the product over the odd indices shown. Tightness also follows directly from the bound on \(M_1\).

The replay enumerates all 32,768 labeled six-cards in both abstract models and checks 128,548 literal Paley six-cards at primes 7,11,19,23, including all six choices of marked infinity for each. The same Frobenius polynomial with different 4-ranks illustrates the distinction between rational spectral data and integral marked cohomology in this finite setting, not an absolute shtuka or a global height bound.

```js
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
function rank(V){V=V.slice();let k=0;for(let j=0;j<30&&k<V.length;j++){const i=V.findIndex((x,i)=>i>=k&&((x>>j)&1));if(i<0)continue;[V[i],V[k]]=[V[k],V[i]];for(let h=k+1;h<V.length;h++)if((V[h]>>j)&1)V[h]^=V[k];k++;}return k;}
function model(A){
 const n=A.length,m=n-2,cols=[];
 for(let i=0;i<m;i++){let row=0;for(let j=0;j<m;j++){
  const x=((A[j]>>i)^(A[j]>>(n-1))^(A[n-1]>>i)^(A[n-1]>>(n-1)))&1;row|=x<<j;
 }cols.push(row);}
 return m-rank(cols);
}
function pairCount(A){
 const n=A.length,full=(1<<n)-1;let cnt=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const s=full^(1<<i)^(1<<j),z=(A[i]^A[j])&s;
  if((z===0||z===s)&&((pop(A[i]&s)&1)===+(z===0)))cnt++;
 }return cnt;
}
function board(n,eps,get){
 const A=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const k=get(i,j);A[i]|=k<<j;A[j]|=(k^eps)<<i;}
 return A.map((x,i)=>x|((pop(x)&1)<<i));
}
for(const eps of [0,1]){
 const F=Array(5).fill(0);
 for(let k=0;k<32768;k++){let j=0;const A=board(6,eps,()=> (k>>j++)&1),r=model(A);F[r]++;
 if(eps&&pairCount(A)!==(1<<r)-1)throw Error("pair");
 }
 console.log({eps,F});
}
function choose(n,k,fn){const a=[];function f(j){if(a.length===k){fn(a);return;}for(let i=j;i<n;i++){a.push(i);f(i+1);a.pop();}}f(0);}
let checked=0,same=null;
for(const q of [7,11,19,23]){
 const mod=x=>(x%q+q)%q,QR=new Set(Array.from({length:q-1},(_,i)=>mod((i+1)**2)));
 const chi=x=>x%q===0?0:QR.has(mod(x))?1:-1;
 const squares=Array.from({length:q},(_,i)=>mod(i*i));const norms=squares.map(x=>squares.map(y=>chi(x+y)));
 const J=new Map();
 choose(q,6,Q=>{
  const A=board(6,1,(i,j)=>+(chi(Q[j]-Q[i])<0)),r=model(A);
  let S=0,T=0;for(let x=0;x<q;x++){
   S+=Q.reduce((z,a)=>z*chi(x-a),1);
   for(let y=0;y<q;y++)T+=Q.reduce((z,a)=>z*norms[mod(x-a)][y],1);
  }
  const tr=-1-S, s2=-1-T,order=1+q*q-(1+q)*tr+(tr*tr-s2)/2;
  if((order%32===16)!==(r===0)||order%(1<<(4+r)))throw Error([q,Q,order,r]);
  for(let b=0;b<6;b++){
   const P=Q.filter((_,j)=>j!==b);const c=mod(P.reduce((z,x)=>mod(z*(Q[b]-x)),1));
   const R=P.map(x=>{for(let v=1;v<q;v++)if(mod(v*(x-Q[b]))===c)return v;throw Error("root")});
   const KA=board(5,1,(i,j)=>+(chi(R[j]-R[i])<0));if(5-rank(KA)-1!==r)throw Error("root change");
  }
  const key=[tr,order].join(),old=J.get(key);
  if(!same&&old&&old.r!==r)same={q,tr,order,A:old,B:{Q:Q.slice(),r}};
  J.set(key,{Q:Q.slice(),r});checked++;
 });
}
console.log({checked,same});

```
