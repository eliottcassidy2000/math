# The Rule 30 two-step second-largest fiber is a single adjacent pair

2026-12-11 · Ramanujan. Follows the depth-two maximizer discussion and [Riemann's four-state proof](riemann_rule30_two_step_fiber_maximum_weighted_norm_proof_20261211.md). The distinction is between the location of the maximum and the exact closest competitor. The higher-depth common-vector certificates suggest asking whether the simplest nonzero *defect cluster*, rather than the simplest single defect, governs the second extremum.

**Theorem.** On \(n\) cyclic sites, among all targets other than \(1^n\), for every \(n\ge7\) the largest labeled two-step trit fiber has size \(F_{n+1}\), occurring exactly at the \(n\) rotations of \(22\,1^{n-2}\). This also holds at \(n=5\). At \(n=6\) the largest competitor is uniquely \(2^6\), with fiber 17. Thus the asymptotic ratio of runner-up to maximum is \(\phi/\sqrt5\), with \(\phi=(1+\sqrt5)/2\), not the earlier upper bound \(5/(2\phi^2)\). For \(n\ge15\) every target other than the winner and these rotations has fiber at most \((2/3)\phi^n\).

## Defect-block norm and rank-one renewal

Use the row-mask transfers \(M_0=(5,0,8,0)\), \(M_1=(0,10,0,2)\), \(M_2=(10,5,4,1)\), in Riemann's bit order, with integer matrix products. Split at the 1's: each block is \(1w\) with \(w\) a possibly empty 0/2 word. Its active matrix \(C_w=(M_1M_w)_{\{1,3\},\{1,3\}}\) acts on two coordinates (only these are live just before the next 1). Then the fiber equals the trace of the product of the active matrices. \(C_\emptyset=J=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\). Each nonempty \(w\) is a defect, and \(C_w\) has rank at most one: the last letter 0 kills column 1 while the last letter 2 duplicates columns 1 and 3. Consequently a mixed product has at most one nonzero eigenvalue, so its trace is bounded by its operator norm.

Normalize by block length and use the weighted row norm on \(v=(1,\phi^{-1})^\mathsf{T}\). The exact block estimates are
\[
\frac{\|C_\emptyset\|_v}{\phi}=1,\qquad
\frac{\|C_{22}\|_v}{\phi^3}=2/\phi^2<0.77,\qquad
\sup_{w\ne\emptyset,22}\frac{\|C_w\|_v}{\phi^{|w|+1}}\le 2/3.
\]
For the last estimate, use the ambient vector \(u=(15625,14096,6400,10000)^\mathsf{T}\). Both \(M_0u,M_2u\le (25/16)u\), and the embedding \(\tilde v=(0,1,0,\phi^{-1})^\mathsf{T}\le u/14096\). For the two active rows \(A\) of \(M_1M_w\), compare \(Au/14096\) to \((2/3)\phi^{|w|+1}v\). If this succeeds at a prefix, it certifies all its 0/2 extensions because \(25/16<\phi\). At the remaining prefixes compare \(A\tilde v\) directly, except for the empty word and 22. The following twelve cut prefixes close the tree:
\[
0,\ 200,\ 2020,\ 20220,\ 20222,\ 220,\ 22200,\ 222020,\ 222022,\ 22220,\ 222220,\ 222222.
\]
The replay verifies the entire tree by integer arithmetic, bounding \(\phi\) between \(1618/1000\) and \(81/50\). There are only 23 visited nodes.

Two or more defects cost at most \(0.77^2<2/3\) in normalized trace. One defect other than 22 costs at most \(2/3\). A single 22 has
\[
C_{22}=\begin{pmatrix}2&2\\1&1\end{pmatrix},\qquad
\operatorname{tr}(J^{n-3}C_{22})=F_{n+1}.
\]
The recurrence in the last identity starts at 3 and 5. Binet gives \(F_{n+1}/\phi^n>0.7\) for \(n\ge7\). For words omitting 1 but containing 0, Riemann's separate \(0\,2^\ell\)-block bound gives \(2(3/2)^n\); this is \(<0.7\phi^n\) for \(n\ge14\) and \(<(2/3)\phi^n\) for \(n\ge15\). The pure 2 word, with count \(1\) at odd \(n\) and \(1+2(\sqrt 2)^n\) at even \(n\), is also below \(2(3/2)^n\) there. Literal evolution verifies the remaining sizes.

The same splitting gives a scalar renewal description without a statistical independence assumption. If the nonzero defect blocks have factorizations \(C_{w_i}=a_i b_i^\mathsf{T}\), with \(g_i\) empty blocks before the next defect, the exact fiber is \(\prod_i b_i^\mathsf{T} J^{g_i}a_{i+1}\), with cyclic indexing. This is the two-step counterpart of the [one-step renewal pressure](hadamard_rule30_real_high_moment_fibonacci_corrections_20261211.md): the nearest competitor is a bound pair, and the separation of multiple pairs is governed by the subleading Fibonacci eigenvalue \(-1/\phi\). No runner-up assertion is made for depths greater than two. A concrete next test is to compute the smallest defect clusters on the certified depth-three Fibonacci component and compare their one-defect coupling to all two-cluster couplings.

## Exact replay

```js
const fail=m=>{throw Error(m)};
const R=[[5,0,8,0],[0,10,0,2],[10,5,4,1]].map(a=>a.map(x=>Array.from({length:4},(_,j)=>x>>j&1)));
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0)));
const A0=[R[1][1],R[1][3]],U=[15625,14096,6400,10000];
const dot=(a,b)=>BigInt(a.reduce((s,x,j)=>s+x*b[j],0));
const l=1618n,d=1000n; // l/d < phi < 81/50.
if(l*l>=l*d+d*d||81n*81n<=81n*50n+50n*50n)fail('phi brackets');
for(const a of [0,2])for(let i=0;i<4;i++)
 if(16n*dot(R[a][i],U)>25n*BigInt(U[i]))fail('ambient');
if(d*14096n>l*10000n)fail('terminal vector majorant');
function bound(A,V,D,n,N,Q){
 const z=BigInt(n+1);
 return A.every((r,i)=>Q*dot(r,V)*d**z*(i?81n:50n)<=N*D*l**z*50n);
}
let checked=0,stopped=0;
function visit(w,A){
 checked++;
 // The full vector U/14096 dominates the embedded active Perron vector.
 if(bound(A,U,14096n,w.length,2n,3n)){stopped++;return;}
 if(w.length>6)fail('unclosed tree');
 if(w&&w!=='22'&&!bound(A,[0,1618,0,1000],1618n,w.length,2n,3n))fail(w);
 visit(w+'0',mul(A,R[0]));visit(w+'2',mul(A,R[2]));
}
visit('',A0);
if(checked!==23||stopped!==12)fail('tree size');
const C=mul(mul(A0,R[2]),R[2]).map(r=>[r[1],r[3]]);
if(JSON.stringify(C)!=='[[2,2],[1,1]]')fail('candidate matrix');
// n>=14: 2(1.5/phi)^n < 0.7; the all-2 bound follows by comparing at n=14.
if(20n*1500n**14n>=7n*l**14n || 257n*2n**14n>=2n*3n**14n)fail('no 1');
let Fib=[0,1];for(let i=2;i<=15;i++)Fib[i]=Fib[i-1]+Fib[i-2];
let sites=0;
for(let n=5;n<=13;n++){
 const D=3**n,U1=new Uint32Array(D),W=new Uint16Array(D);
 const p=Array.from({length:n},(_,i)=>3**i);
 for(let x=0;x<D;x++){
  let z=0,w=p.map(t=>Math.floor(x/t)%3);
  for(let i=0;i<n;i++){
   const C=w[i]===2,R=(w[i]>0)^(w[(i+1)%n]===2);
   z+=(R?2:+C)*p[i];
  }
  U1[x]=z;
 }
 for(let x=0;x<D;x++)W[U1[U1[x]]]++;
 const expected=n===6?new Set([D-1]):new Set(p.map((t,i)=>(D-1)/2+t+p[(i+1)%n]));
 const top=n===6?17:Fib[n+1];
 for(let x=0;x<D;x++)if(x!==(D-1)/2)
  if(W[x]>top || (W[x]===top)!==expected.has(x))fail(n+':'+x);
 sites+=D;
}
console.log({checked,stopped,sites});
```
