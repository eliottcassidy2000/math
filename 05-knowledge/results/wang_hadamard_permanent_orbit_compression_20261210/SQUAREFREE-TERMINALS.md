# Wang doubling: contract internal chains without losing overlaps

**Proved exact marked-coefficient reduction.** The
[private-block overlap discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796884028466339)
suggests keeping joint occupancy until the component count is complete.
For [the doubled permanent](DOUBLING-COEFFICIENTS.md), paths through
different marked vertices cannot be summed as independent ordinary
weights: they may compete for an internal vertex. A squarefree Schur
complement keeps precisely that information. This gives a fixed-size
terminal test for each fixed distance from the top marked coefficient,
not a proof of nonvanishing at t=1.

## Identity

Use A=[[1,1],[1,-1]], K=[[1,-1],[-1,-1]] and
F_C(t)=per(C⊗A+tI⊗K). For S a set of marked base vertices, write U for
its complement and D=diag(z_i:i∈S). Work in Z[z_i:i∈S]/(z_i²:i∈S), or
extend coefficients to the ring of C. Define

    E = C_UU + C_US D (I−C_SS D)^(-1) C_SU,
    L = det(I−C_SS D)^(-2).

The inverses are finite expansions in the nilpotent variables. The
weight of terms with one mark on exactly each vertex of S and none
elsewhere, with t suppressed, is

    (-2)^|S| [∏_(i∈S) z_i] L · per(E⊗A).

Here the coefficient operator applies to the whole product. The empty
permanent is 1. Summing over |S|=k gives [t^k]F_C(t).

## Proof

A mark occupies one row and one column at its base vertex, leaving
one C-assignment in and one out. If u and v are the remaining row and
column bits, the marked entry is K[1-u,1-v]=-A[u,v]. Summing the
outgoing row bit u against the C-edge factor A[u,w] gives −2 δ(v,w).
Thus each marked vertex contributes −2, and matches the column bit
carried into that vertex to the column bit of its successor.

The remaining base edges decompose canonically into directed paths
between physical row/column terminals in U and directed cycles contained
in S. A path has exactly one surviving A factor between its terminal
bits; its C-edge weights multiply, and every internal vertex supplies
its z mark. The path sum is exactly the corresponding E entry from
the geometric-series inverse. The terminal permanent assembles a
bijection of actual terminal rows to actual terminal columns; no stub
factorial is needed.

Each internal cycle contributes two surviving bit choices, hence
twice its C-edge weight times its vertex marks. The product over such
cycles of (1+2·weight·marks) is L in the squarefree ring: over the
rationals expand −log det(I−C_SS D) as sum of traces divided by walk
length. Only simple cycles survive squarefree reduction, with exactly
that many possible starts. Exponentiating twice the trace series gives
the claimed product, and the identity has integral coefficients,
so it holds after arbitrary base-ring substitution. The coefficient
of the product of all z's retains precisely the mutually disjoint
paths and cycles using every marked vertex once. This last step is why
ordinary independent path sums would be wrong.

## First layer below the top

Parity removes t^(n−1). For t^(n−2), there are just two unmarked
terminals u,v. The polynomial identity

    per([[a,b],[c,d]]⊗A) = -8abcd

holds by grouping terms by the number of cross-block assignments.
Zero or two in each direction factors through per(A)=0; one each
leaves the coefficient -8. Thus the entire layer is a sum over
unordered pairs U, using the single squarefree coefficient of
L E_uu E_uv E_vu E_vv and prefactor -8(-2)^(n−2). At the top layer
U is empty and L recovers the former two-color cycle-cover formula.
Neither identity asserts these layers have a common sign.

## Exact runnable replay

The program compares the full ordinary polynomial permanent with the
chain/cycle contraction for 48 seeded integer matrices, n=1–4,
including nonsymmetric matrices and nonzero diagonals. The squarefree
side builds its cycles and simple paths directly, independent of the
ordinary polynomial subset permanent.

```js
const check = ()=>{
const A=[[1,1],[1,-1]],K=[[1,-1],[-1,-1]];
const bitCount=s=>s.toString(2).replaceAll("0","").length;
function perPolynomial(M,polyProduct,zero,one,plus) {
 const n=M.length,D=Array.from({length:1<<n},zero);D[0]=one;
 for(let m=1;m<D.length;m++){
  const i=bitCount(m)-1;
  for(let j=0;j<n;j++)if(m>>j&1) D[m]=plus(D[m],polyProduct(D[m^(1<<j)],M[i][j]));
 }return D.at(-1);
}
function check(C){
 const n=C.length, N=2*n, one=[1n];
 const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
 const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);a.forEach((v,i)=>b.forEach((w,j)=>c[i+j]+=v*w));return c;};
 const M=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>[BigInt(C[i>>1][j>>1]*A[i&1][j&1]),BigInt((i>>1)===(j>>1)?K[i&1][j&1]:0)]));
 const want=perPolynomial(M,mul,()=>[0n],one,add), seen=Array(N+1).fill(0n);
 for(let s=0;s<(1<<n);s++){
  const S=[],U=[];for(let i=0;i<n;i++)((s>>i&1)?S:U).push(i);
  const m=S.length,L=1<<m;
  const zero=()=>Array(L).fill(0n);
  const plus=(a,b)=>a.map((x,j)=>x+b[j]);
  const prod=(a,b)=>{const c=zero();for(let i=0;i<L;i++)if(a[i])for(let j=0;j<L;j++)if(!(i&j)&&b[j])c[i|j]+=a[i]*b[j];return c;};
  let cycles=zero();cycles[0]=1n;
  for(let a=0;a<m;a++){
   function dfs(prev,mask,w){
    const f=zero();f[0]=1n;f[mask]=2n*w*BigInt(C[S[prev]][S[a]]);cycles=prod(cycles,f);
    for(let j=a+1;j<m;j++)if(!(mask>>j&1))dfs(j,mask|(1<<j),w*BigInt(C[S[prev]][S[j]]));
   }dfs(a,1<<a,1n);
  }
  const E=U.map(i=>U.map(j=>{const p=zero();function walk(v,b,w){p[b]+=w*BigInt(C[v][j]);for(let k=0;k<m;k++)if(!(b>>k&1))walk(S[k],b|(1<<k),w*BigInt(C[v][S[k]]));}walk(i,0,1n);return p;}));
  const P=Array.from({length:2*U.length},(_,i)=>Array.from({length:2*U.length},(_,j)=>E[i>>1][j>>1].map(x=>x*BigInt(A[i&1][j&1]))));
  const e=zero();e[0]=1n;
  seen[m]+=(-2n)**BigInt(m)*prod(cycles,perPolynomial(P,prod,zero,e,plus))[L-1];
 }
 if(want.some((v,i)=>v!==seen[i])) throw Error("coefficient mismatch");
}
let state=19;
const rnd=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0; return (state>>>19)%7-3;};
for(let n=1;n<=4;n++)for(let j=0;j<12;j++)check(Array.from({length:n},()=>Array.from({length:n},rnd)));
return "48 complete coefficient vectors agree (n=1..4; nonsymmetric, signed, nonzero diagonals allowed)";
};
console.log(check());
```
