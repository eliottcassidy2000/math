# Two Smith ledgers determine every independent-fiber inflation critical group, at every prime

Let G be a connected d-regular graph on m vertices, d>0, A its adjacency matrix, L=dI−A. Replace each vertex by k≥2 independent copies and every edge by the full K_{k,k}. Denote the resulting graph G[k]. Its adjacency is A⊗J_k. The statement below applies equally to integer regular directed adjacency matrices with Laplacian corank one, using torsion of the full Laplacian cokernel. We do not claim this computation for an entire cubical complex whose attachment graph is G[k].

**Theorem (all primes, arbitrary k, including p dividing d and k).** Fix a prime p, put s=v_p(k), t=v_p(d), w=s+t. Let a_i and ell_i, i=1,...,m, be p-adic Smith valuations of A and L respectively, including 0 for units and infinity for zero diagonal factors. For j≥0 put h=max(0,j−w). The log_p of the number of vectors in the kernel of the inflated Laplacian modulo p^j is
\[
F(j)=(k-1)m\min(j,w)+
\begin{cases}
\sum_i\min(j,h+a_i,w),&h\le s,\\
\sum_i\min(j,s+\ell_i,h+t),&h\ge s.
\end{cases}
\]
At equality the formulas agree. For e≥1, the multiplicity of C_(p^e) in the critical group is 2F(e)−F(e−1)−F(e+1). The single infinite valuation (free line) cancels. Thus the two *separate* base Smith ledgers suffice; no joint eigenbasis, integral splitting, or off-diagonal extension data need be supplied to compute the abstract finite group.

## Literal reference/difference presentation

In each fiber write u_1=z, u_i=z+y_i (i≥2). Subtract first output row from each of the remaining output rows; these operations are integral unimodular, with remaining outputs kd y_i, first output kL z−AΣ y_i. Replace one y-coordinate by the sum and keep k−2 of the others. The same unimodular change among difference rows yields (k−2)m independent scalar factors kd and a remaining presentation
\[
B=\begin{pmatrix}kdI&0\\-A&kL\end{pmatrix}.
\]
It is important that the sum/difference rational orthogonal decomposition is not used as an integral change of basis.

## Kernel counting, including simultaneous bad primes

Work modulo p^j. The top equation forces x into p^h M modulo p^j, M=Z_p^m; there are p^{m min(j,w)} such x. The lower equation is the zero fiber of the homomorphism (x,y) ↦ −Ax+kLy with domain p^h M/p^j M × M/p^j M. Its image is the lattice W=p^h AM+p^s LM modulo p^j. Since A+L=dI:
* If h≤s, W=p^h AM+p^w M: add p^s AM (already contained) to p^s LM, or subtract it to reverse the step.
* If h≥s, W=p^s LM+p^(h+t) M: now p^h LM is already contained.

The index of W+p^j M in M is p to the sum of min(j,h+a_i,w) or min(j,s+ell_i,h+t) respectively, by Smith reduction of just one operator. The domain/image order quotient gives the stated kernel size, after the (k−2)m independent scalar factors. The two expressions at h=s are the same lattice. Smith diagonalization gives F(j)=Σ min(j,b_i) for the inflated valuations b_i, hence the second finite difference extracts exact multiplicities. No spectral diagonalization or regularity of an eigenvector lattice has been assumed.

For p not dividing k the ordinary averaging decomposition follows with K(G)[p^∞] plus (k−1)m copies of the p-part of C_d. As j grows, F(j)−j stabilizes to the total torsion valuation, which is also consistent with the spanning-tree formula τ(G[k])=k^(m−2)(kd)^(m(k−1))τ(G).

## Exact checks

Petersen has vertex set 2-subsets of five labels, adjacent when disjoint; Desargues is its bipartite double. The ordered-partner attachment is the independent twofold inflation of Desargues. Write exponent:multiplicity for the primary cyclic groups. The twofold ordered graph has p=2 {1:16,2:6,4:1,5:4}, p=3 {1:21}, p=5 {1:3}. The *threefold* inflation, where the fiber factor and degree share the prime 3, has p=2 {2:1,3:4}, p=3 {1:2,2:20,3:19}, p=5 {1:3}. The fourfold has p=2 {1:8,2:40,3:8,4:6,6:1,7:4}. The eightfold has p=2 {1:8,3:120,5:8,6:6,8:1,9:4}. These data retain the abstract integral group, not a canonical reflection-equivariant basis.

Independent modular elimination of the *full inflated Laplacian* checks the formula on all 165 connected labeled regular simple graphs of orders 2..6 (counts 1,1,4,13,146), k=2,3,4,6, p=2,3,5, giving 1,980 graph/fiber/prime instances through precision p^10; 418 have p dividing both k and d. Desargues k=2,3,4,8 checked at p=2,3,5 through precision p^13. The code computes the Smith valuations via minimal valuation pivot, scales by the inverse unit and clears a column modulo p^J independently of the kernel formula.

[Archived Petersen-to-K6 incidence transport](https://github.com/eliottcassidy2000/math/blob/42475faa2bb9d4d493ff61068f4913c0dae9c312/research/petersen-opposite-triangle-vertices-critical-group-transfer.md) and [March session S191 spectral projection](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f) distinguish actual integral images from rational modes. [Ducey–Sin, The Smith group and the critical group of the Grassmann graph, §3](https://people.clas.ufl.edu/sin/files/grassmann2.pdf) uses localization filtrations to read elementary divisors; the formula here computes the complete kernel filtration by elementary ideal arithmetic. This is an independent derivation of a general inflation formula, not an assertion of literature priority. The next test is extension to varying fiber sizes or a named module action; the identity A+L=dI is crucial.

### Replay (JavaScript)

```javascript

function vp(x,p){if(x===0n)return Infinity;let v=0n;while(x%p===0n){x/=p;v++}return Number(v)}
function inv(a,m){let [x,y,u,v]=[a,m,1n,0n];while(y){let f=x/y;[x,y]=[y,x%y];[u,v]=[v,u-f*v]}if(x!==1n)throw Error('not unit');return (u%m+m)%m}
function pSmith(X,p,J){p=BigInt(p);let q=p**BigInt(J),n=X.length,M=X.map(r=>r.map(x=>(BigInt(x)%q+q)%q)),out=[];for(let i=0;i<n;i++){let best=J,bi=-1,bj=-1;for(let a=i;a<n;a++){for(let b=i;b<n;b++){let v=vp(M[a][b],p);if(v<best){best=v;bi=a;bj=b;if(v===0)break}}if(best===0)break}if(bi<0){while(out.length<n)out.push(J);break}[M[i],M[bi]]=[M[bi],M[i]];for(let a=0;a<n;a++)[M[a][i],M[a][bj]]=[M[a][bj],M[a][i]];out.push(best);let div=p**BigInt(best),iv=inv(M[i][i]/div,q/div);for(let a=i+1;a<n;a++){let c=(M[a][i]/div*iv)%(q/div);if(c)for(let b=i;b<n;b++)M[a][b]=(M[a][b]-c*M[i][b]+q*q)%q} }return out}
function lap(A){let d=A[0].reduce((x,y)=>x+y,0);return A.map((r,i)=>r.map((x,j)=>(i===j?d:0)-x))}
function blow(A,k){let n=A.length;return Array.from({length:n*k},(_,i)=>Array.from({length:n*k},(_,j)=>A[Math.floor(i/k)][Math.floor(j/k)]))}
function connect(A){let s=new Set([0]),q=[0];for(let i=0;i<q.length;i++)A[q[i]].forEach((x,j)=>{if(x&&!s.has(j)){s.add(j);q.push(j)}});return q.length===A.length}
function kernel(A,k,p,J){let m=A.length,d=A[0].reduce((x,y)=>x+y,0),s=vp(BigInt(k),BigInt(p)),t=vp(BigInt(d),BigInt(p)),w=s+t,a=pSmith(A,p,J),ell=pSmith(lap(A),p,J),l=pSmith(lap(blow(A,k)),p,J),seen=[];for(let j=0;j<=J;j++){let h=Math.max(0,j-w),f=(k-1)*m*Math.min(j,w)+(h<=s?a.reduce((v,x)=>v+Math.min(j,h+x,w),0):ell.reduce((v,x)=>v+Math.min(j,s+x,h+t),0));let g=l.reduce((v,x)=>v+Math.min(j,x),0);if(f!==g)throw Error(JSON.stringify({m,d,k,p,j,a,ell,l,f,g}));seen.push(f)}return l}
let graphs=[];for(let n=2;n<=6;n++){let e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);for(let mask=1;mask<2**e.length;mask++){let deg=Array(n).fill(0),A=Array.from({length:n},()=>Array(n).fill(0));for(let b=0;b<e.length;b++)if((mask>>b)&1){let [i,j]=e[b];A[i][j]=A[j][i]=1;deg[i]++;deg[j]++}if(deg.every(d=>d===deg[0])&&connect(A))graphs.push(A)}}
let counts={},total=0,shared=0;for(let A of graphs){counts[A.length]=(counts[A.length]||0)+1;for(let k of [2,3,4,6])for(let p of [2,3,5]){kernel(A,k,p,10);total++;if(k%p===0&&A[0].reduce((x,y)=>x+y,0)%p===0)shared++}}
let P=[],pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);P=pairs.map(a=>pairs.map(b=>a.every(x=>!b.includes(x))?1:0));let D=Array.from({length:20},(_,i)=>Array.from({length:20},(_,j)=>i%2!==j%2?P[i>>1][j>>1]:0));let cubic={};for(let k of [2,3,4,8]){cubic[k]={};for(let p of [2,3,5])cubic[k][p]=kernel(D,k,p,13).filter(v=>v>0&&v<13).reduce((o,v)=>(o[v]=(o[v]||0)+1,o),{})}
console.log({counts,total,shared,cubic})

```
