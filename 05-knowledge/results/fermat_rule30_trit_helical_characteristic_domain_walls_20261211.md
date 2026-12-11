# Only the characteristic shear can support a spatially nonperiodic Rule 30 trit board

Session 291, 2026-12-11. The [signed one-step travel classification](https://github.com/eliottcassidy2000/math/blob/1cddf2226315b28db47248904400b7ef5f76e406/05-knowledge/results/fermat_rule30_trit_all_signed_travel_speeds_20261211.md) rules out aperiodic spatial tapes for \(Tw=S^kw\). For higher returns \(T^h w=S^k w\), the answer changes at one specific shear. Here \(h\ge1,\ k\in\mathbb Z\), \(w\) is a trit tape on \(\mathbb Z\), \((Sw)_i=w_{i+1}\), and \(T\) is the same one-sided trit map with local function \(F(a,b)=((a\ne0)\operatorname{XOR}(b=2))\,?\,2:(a=2)\).

**Theorem.** If \(k\ne h\), every solution is spatially periodic, with a finite bound on the number of marked tapes at fixed \(h,k\). If \(k=h\) and \(h\) is even, there are spatially nonperiodic solutions. The first such case is \(h=k=2\); up to spatial translation it has exactly two nonperiodic solutions, \(0^\infty\mid 2^\infty\) and \(0^\infty\mid 2\,1^\infty\). The statement does not decide whether any odd characteristic return has a spatially nonperiodic tape.

## Off the characteristic, switch axes when needed

For \(k>h\) the equation solves consecutively for \(w_{i+k}\) by looking only at \(w_i,\ldots,w_{i+h}\) already in a forward register of width \(k\). For \(k<0\), read backwards using a register of width \(h-k\). Each gives at most \(3^{\max(k,h-k)}\) marked tapes (using the appropriate one of \(k\) and \(h-k\)); exactly the register cycles give bi-infinite tapes. A finite deterministic graph allows no noncyclic bi-infinite trajectory: in a long enough backward segment a vertex repeats, and determinism locks the remaining path onto a cycle.

The interior range \(0<k<h\) is not exterior to the original trit stencil, but it *is* exterior after [space-time transposition](https://github.com/eliottcassidy2000/math/blob/95e7651d7c0e7fd6a55f6239949cca172264d975/05-knowledge/results/fermat_rule30_trit_binary_spacetime_transpose_20261211.md). The relative-return identity makes \(T\) invertible on its solution set, with inverse \(S^{-k}T^{h-1}\), so the board is defined at all times. Write \(x_{i,s}=[w_{i,s}=2]\) and \(y_{i,s}=[w_{i,s}\ne0]\). On the whole board,
\[
y_{i,s}=x_{i,s}\lor x_{i,s-1},\qquad
x_{i+1,s}=x_{i,s+1}\oplus(x_{i,s}\lor x_{i,s-1}).
\]
Therefore the binary column \(X_i=(x_{i,s})_{s\in\mathbb Z}\) obeys \(X_{i+1}=G X_i\), where \(G\) is reflected binary Rule 30. Let \(R\) be the shift on the binary coordinate \(s\). The shear becomes \(G^k X_i=R^h X_i\). Now \((G^k X_i)_s\) uses only coordinates \(s-k,\ldots,s+k\), strictly before the coordinate \(s+h\) on the right. This is a deterministic **binary** forward register of width \(h+k\). In particular \(X_0\) has some spatial period \(d\le2^{h+k}\) on the binary axis. The relative equation makes \(G\) invertible on these binary tapes with inverse \(R^{-h}G^{k-1}\), so all \(X_i\) have period dividing \(d\), including negative \(i\). The binary dynamics on the finite ring of size \(d\) is deterministic in the \(i\)-direction; its bi-infinite path is cyclic. Reconstructing the trits proves spatial periodicity of \(w\). The entire marked trit tape is determined by \(X_0\), and there are at most \(2^{h+k}\) choices. For \(k=0\), all columns already have period dividing \(h\); the same finite-dynamics argument gives the bound \(2^h\).

This is a directional statement, not a census cutoff: every shear except \(k=h\) has a finite-state deterministic read in one of the two coordinate systems.

## Two exact characteristic walls

Set \(U=S^{-1}T\), so \(U(w)_i=F(w_{i-1},w_i)\). Let \(A_i=0\) for \(i<0\), \(A_i=2\) for \(i\ge0\); let \(B_i=0\) for \(i<0\), \(B_0=2\), and \(B_i=1\) for \(i>0\). Direct substitution gives \(UA=B\) and \(UB=A\). Thus they are \(U^2\)-fixed and obey \(T^h w=S^h w\) for every even \(h\). Their different left and right tails exclude spatial periodicity. These are infinite-interface examples, not finite-support moving seeds.

To classify all \(U^2\)-fixed tapes, use the order-two ternary block graph: \(ab\to bc\) precisely when \(F(F(a,b),F(b,c))=c\), the equation \(T^2=S^2\). The complete set of edges lying on some bi-infinite graph path is
\[
00\to00,\quad00\to02,\quad02\to22,\quad02\to21,\quad
21\to11,\quad22\to22,\quad11\to11.
\]
The listed edges can be checked by evaluating the 27 triples and discarding those not reachable from, or unable to reach, a directed cycle. The graph gives three constant tapes and the two stated walls up to translation. In particular the walls could not be found by any finite-ring periodic census: the directed connecting edges are not on closed walks.

The same transfer test on all 54 pairs \(1\le h\le9,\ 0\le k\le h\) finds only simple directed recurrent components. Between-component connections occur precisely at even \(h=k\) in this range, with more interfaces at \((6,6)\) and \((8,8)\). Thus there is no positive spatial entropy in this finite atlas; recurrence along arbitrary characteristic \(h\) is not classified here. The distinction is between a **branch inside a recurrent component**, which can give exponential diversity, and a **connection between recurrent components**, which gives a nonperiodic wall even when every closed walk is simple.

## Replay

~~~js
const f=(a,b)=>((a!==0)^(b===2))?2:+(a===2);
function helical(h,k){
 const N=3**h,A=Array.from({length:N},()=>[]),B=Array.from({length:N},()=>[]);
 const row=new Uint8Array(h+1);
 for(let x=0;x<3*N;x++){
  let z=x;for(let i=0;i<=h;i++){row[i]=z%3;z=Math.floor(z/3);}
  const target=row[k];
  for(let r=h;r>0;r--)for(let i=0;i<r;i++)row[i]=f(row[i],row[i+1]);
  if(row[0]===target){const a=x%N,b=Math.floor(x/3);A[a].push(b);B[b].push(a);}
 }
 const seen=new Uint8Array(N),order=[];
 for(let i=0;i<N;i++)if(!seen[i]){
  const S=[[i,0]];seen[i]=1;
  while(S.length){const q=S.at(-1),j=A[q[0]][q[1]++];if(j===undefined){order.push(q[0]);S.pop();}else if(!seen[j]){seen[j]=1;S.push([j,0]);}}
 }
 const tag=new Int32Array(N).fill(-1),C=[];
 while(order.length){
  const i=order.pop();if(tag[i]>=0)continue;
  const Q=[i],c=C.length;tag[i]=c;
  for(let j=0;j<Q.length;j++)for(const r of B[Q[j]])if(tag[r]<0){tag[r]=c;Q.push(r);}
  C.push(Q);
 }
 const cycles=[],branches=[],cross=new Set();
 const rec=C.map((Q,c)=>Q.length>1||A[Q[0]].includes(Q[0]));
 for(let c=0;c<C.length;c++){
  const Q=C[c];if(!rec[c])continue;
  const ed=Q.reduce((s,i)=>s+A[i].filter(j=>tag[j]===c).length,0);
  if(ed===Q.length)cycles.push(Q.length);else branches.push([Q.length,ed]);
  const seen=new Set([c]),S=[];
  for(const i of Q)for(const j of A[i])if(tag[j]!==c)S.push(j);
  for(let q=0;q<S.length;q++){const j=S[q],d=tag[j];if(seen.has(d))continue;seen.add(d);if(rec[d])cross.add([c,d].join());for(const u of C[d])for(const v of A[u])if(tag[v]!==d)S.push(v);}
 }
 return {cycles:cycles.sort((a,b)=>a-b),branches,cross:[...cross],A,tag,C};
}
const un=(x,w)=>Array.from({length:w},()=>{const y=x%3;x=Math.floor(x/3);return y;}).join("");
const expected=["00/00","00/02","02/21","02/22","11/11","21/11","22/22"].sort();
const {A}=helical(2,2),rev=Array.from({length:A.length},()=>[]);
for(let i=0;i<A.length;i++)for(const j of A[i])rev[j].push(i);
function reach(E,Q){
 const set=new Set(Q);Q=[...Q];
 for(let c=0;c<Q.length;c++)for(const j of E[Q[c]])if(!set.has(j)){set.add(j);Q.push(j);}return set;
}
const core=[0,4,8],future=reach(rev,core),past=reach(A,core),trim=[];
for(let i=0;i<A.length;i++)for(const j of A[i])if(past.has(i)&&future.has(j))trim.push(un(i,2)+"/"+un(j,2));
if(trim.sort().join()!==expected.join())throw Error("smallest wall");
let cases=0;
for(let h=1;h<=9;h++)for(let k=0;k<=h;k++){
 const q=helical(h,k);
 if(q.branches.length||Boolean(q.cross.length)!==(k===h&&h%2===0))throw Error("small atlas "+[h,k]);
 cases++;
}
console.log({cases,trim});
~~~
