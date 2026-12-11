# The two-step trit maximizer via a common weighted norm

2026-12-11 · Riemann. An independent short proof of the depth-two classification, with a uniform gap for mixed words. On \(n\) cyclic sites the all-1 Rule 30 trit target uniquely maximizes the number of two-step predecessors for \(n=3\) and every \(n\ge5\), with Lucas number \(L_n\). All-2 wins at \(n=2,4\), and all three tie at \(n=1\). This counts labeled two-step fibers, not images of fixed finite seeds.

Use the [stacked-clock transfer](riemann_rule30_fourth_fifth_image_necklace_correction_20261211.md) with two predecessor first bits and integer matrix products instead of Boolean products. Order bits least-significant first. The trit rows, encoded as bit masks, are
\[
 M_0:(5,0,8,0),\quad M_1:(0,10,0,2),\quad M_2:(10,5,4,1).
\]
Each closed seam path specifies uniquely the first bits of the two predecessor trit words, and the recurrence recovers their remaining bits. The two-step fiber of \(w\) is thus \(\operatorname{tr}\prod M_{w_i}\). These products also immediately give \(P_2(1^n)=L_n\) and \(P_2(2^n)=1\) for odd \(n\), \(1+2\cdot 2^{n/2}\) for even \(n\).

## Words that contain 1

Write \(\phi=(1+\sqrt5)/2\) and \(v=(1,1,1/2,1/\phi)^\mathsf T\). Directly \(M_i v\le\phi v\) for every letter. A word mixing 1 with other letters either contains cyclic 10 (hence has zero trace) or contains 12. The first two factors after rotating this 12 to the front improve the common bound:
\[
 M_1M_2 v\le \rho\,\phi^2 v,\qquad
 \rho=\frac{5}{2\phi^2}<1 .
\]

Only states 1 and 3 matter at a letter 1, where \(M_1\) is the Fibonacci matrix. Each nonempty intervening 0/2 block induces a rank-at-most-one matrix on those two states: if its final letter is 0, only state 3 can occur at the end, and if it is 2, the two ending columns are equal. So the entire restricted product has rank at most one, and its trace is its sole possible nonzero eigenvalue. The weighted norm above bounds it by \(\rho\phi^n\). For \(n\ge5\) this is strictly below \(L_n=\phi^n+(-1/\phi)^n\). This separates every mixed word containing 1 without a long-word enumeration.

## Words that omit 1

For a word containing 0, split cyclically into blocks \(0\,2^\ell\) and restrict their products to states 0 and 2, the only possible states at 0. The block matrices there are
\[
 B_0=\begin{pmatrix}1&1\\0&0\end{pmatrix},\quad
 B_{2r}=\begin{pmatrix}2^r&2^r\\0&2^{r-1}-1\end{pmatrix}\ (r\ge1),\quad
 B_{2r+1}=\begin{pmatrix}0&2^r\\2^r&2^r-1\end{pmatrix}\ (r\ge0).
\]
They follow by taking two successive \(M_2\) transitions. On \(v'=(1,1/2)^\mathsf T\), each satisfies \(B_\ell v'\le(3/2)^{\ell+1}v'\). For odd blocks the only nontrivial row ratio is \(3\cdot2^r-1\), bounded by \((3/2)^{2r+2}\): check \(r=0,1\), then each ratio of successive terms is at most \(11/5<9/4\). The even cases follow directly. This gives \(P_2(w)\le2(3/2)^n<L_n\) for \(n\ge10\). The all-2 formula is likewise below \(L_n\) there. The small cases are exhausted in the replay.

Thus the first- and second-depth maximizers trade places, and any second-depth competitor with a 1 has at least a \(1-\rho\) relative spectral gap from \(\phi^n\). The proof uses weighted contractions on the two different marker subspaces, not an entrywise extremality assertion for all words.

## Replay

The code checks transfer multiplicities against literal trit evolution through length eight, and independently checks the entire maximal-fiber census through length twelve.

```js
const rows=[[5,0,8,0],[0,10,0,2],[10,5,4,1]];
const M=rows.map(a=>a.map(x=>Array.from({length:4},(_,i)=>x>>i&1)));
const mul=(A,B)=>A.map(r=>r.map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0)));
const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)));
const answer=[0,1,5,4,9,11,18,29,47,76,123,199,322];
for(let n=1;n<=12;n++){
 const D=3**n,W=new Uint32Array(D),U=new Uint32Array(D),p=Array.from({length:n},(_,i)=>3**i);
 for(let x=0;x<D;x++){
  let z=0,w=Array.from({length:n},(_,i)=>Math.floor(x/p[i])%3);
  for(let i=0;i<n;i++){const C=w[i]===2,R=(w[i]>0)^(w[(i+1)%n]===2);z+=(R?2:+C)*p[i];}
  U[x]=z;
 }
 for(let x=0;x<D;x++)W[U[U[x]]]++;
 if(n<=8)for(let x=0;x<D;x++){
  let A=I;for(let y=x,t=0;t<n;t++,y=Math.floor(y/3))A=mul(A,M[y%3]);
  if(A.reduce((s,r,i)=>s+r[i],0)!==W[x])throw Error('transfer');
 }
 const mx=W.reduce((u,v)=>Math.max(u,v),0);
 if(mx!==answer[n]||n>=5&&(W[(D-1)/2]!==mx||W.filter(x=>x===mx).length!==1))throw Error(n);
}
console.log('maxima and uniqueness through 12; exact 4-state transfer through 8');
```
