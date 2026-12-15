# Full Boolean Moore incidence is a cut-cycle projector condition

The [three-to-five incidence chart](https://github.com/eliottcassidy2000/math/blob/264fd06983073e1fea234cb11bf324b7a90b39ce/research/heraclitus_tetrahedral_petersen_five_port_boolean_completion_20261215.md) keeps only the off-incidence face-to-port block at six addresses. This note restores **all** the blocks over F₂. It determines when one can pass the Boolean Moore relation, and translates all optional port-link removals into marked projectors.

Let q≥3 be the number of named faces; port labels are the unordered face pairs. Let N be ordinary face-port incidence. Port links are symmetric, loopless, and may only join disjoint pairs. Write A for their matrix and
```text
 B = [[0,N],[N^T,A]].
```
Ask for the Boolean shape B²+B=J on all nodes. This is the odd-degree-graph reduction of the diameter-two Moore identity, but a parity pass does not enforce counts or uniform degrees.

**Existence iff q=0 mod 4.** The face block is NNᵀ=(q−2)I+J, so q must be even. With q even, B²+B has trace zero because B is symmetric with zero diagonal: every undirected edge is counted twice. Therefore q+q(q−1)/2 must be even, forcing 4|q. Conversely take A₀ to be the matrix that joins every disjoint pair of ports. On the port space write L=NᵀN. Over F₂, A₀=J+I+L, since L counts intersection size modulo two. We have L²=0 using NNᵀ=J and the two ends in each port; LJ=JL=0; and J²=0 on the even-sized port space. So A₀²=I and A₀²+A₀=J+L. Directly N A₀=J+N (each face appears in q−3 disjoint ports relative to a nonincident port). Together these are all the blocks. At q=4 this is Petersen. At q=8 it is very far from an ordinary Moore graph: face degree 7 and port degree 17.

## The exact space of deletions

For q divisible by four, remove links from A₀ using a symmetric zero-diagonal matrix X supported on disjoint pairs, so A=A₀+X. **The result passes all the Boolean blocks iff NX=0 and X²=X.** Necessity: the cross block gives NX=0; the port diagonal gives even degree of the deletions, i.e. JX=XJ=0. Symmetry gives L X=X L=0, so A₀X=XA₀=X. In the port square cross terms cancel and the residual equation is X²+X=0. Conversely X²=X implies even deletion degree on the diagonal; the same calculations prove every block.

Thus each column is a cycle-space vector on the **complement** of its named pair, and the simultaneous deletions are exactly the symmetric projections meeting this incidence support. The image is nondegenerate for the standard dot product (kernel is its orthogonal complement), and alternating: for y=Xv one has y·y=vᵀXv=0. In particular the rank of the deletion projector is even. No higher arithmetic precision or edge count is read by this criterion.

## Eight addresses: a transitive affine menu cannot make the pass regular

Take the addresses to be F₈ and require invariance under all maps x↦a x+b, a≠0. This group is transitive on the ports, so A-regularity is automatic. It has six orbits on unordered disjoint port pairs, of sizes 14,56,56,56,14,14. Exhausting the 64 orbit unions, **only A₀ passes the full Boolean equation**. In particular there are three choices with port-added degree five that pass the cross block (giving total degree seven at every node), but all fail the port block. This is only an obstruction under AGL(1,8) symmetry, not a nonexistence proof for arbitrary regular deletions or for unrelated degree-seven Moore graphs. It extends the q=6 failure: a parity stencil can lift in total at q=8, yet the regular constraint fails in this symmetric menu.

The orbit census uses F₈=F₂[t]/(t³+t+1). It checks face-to-port parity by XOR of the endpoints of linked ports and checks every port-to-port entry including the diagonal:
```js
function agl(){
 const q=8, mask=(1<<8)-1;
 const E=[];for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)E.push((1<<i)|(1<<j));
 const J=new Map(E.map((e,i)=>[e,i]));
 function mult(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&8)a^=11;}return c;}
 const P=[];for(let a=1;a<q;a++)for(let b=0;b<q;b++)P.push(E.map(e=>J.get(Array.from({length:q},(_,i)=>i).reduce((s,i)=>s|((e>>i&1)?1<<(mult(a,i)^b):0),0))));
 const seen=new Set(),O=[];
 const key=(i,j)=>i<j?i*28+j:j*28+i;
 for(let i=0;i<28;i++)for(let j=i+1;j<28;j++)if(!(E[i]&E[j])&&!seen.has(key(i,j))){const S=[...new Set(P.map(f=>key(f[i],f[j])))];S.forEach(x=>seen.add(x));O.push(S);}
 const out=[],pc=(x)=>{let a=0;while(x){a++;x&=x-1;}return a;};
 for(let s=0;s<(1<<O.length);s++){
 const A=Array(28).fill(0);for(let o=0;o<O.length;o++)if(s>>o&1)for(const z of O[o]){const i=Math.floor(z/28),j=z%28;A[i]|=1<<j;A[j]|=1<<i;}
 const d=pc(A[0]);let cross=true, port=true;
 for(let i=0;i<28;i++){let x=0;for(let j=0;j<28;j++)if(A[i]>>j&1)x^=E[j];if(x!==(mask^E[i]))cross=false;
  for(let j=0;j<28;j++)if(((pc(A[i]&A[j])+((A[i]>>j)&1)+pc(E[i]&E[j]))&1)!==1)port=false;
 }
 if(cross||d===5)out.push([s,d,cross,port]);
 }
 return {sizes:O.map(o=>o.length),origins:O.map(o=>[Math.floor(o[0]/28),o[0]%28]),out};
}
console.log(agl());
```
