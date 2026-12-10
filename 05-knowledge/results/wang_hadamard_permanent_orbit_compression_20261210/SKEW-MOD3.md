# Ternary cancellation proves Wang for skew Hadamards of order 4 mod 12

**Theorem.** Every skew-Hadamard matrix H of order n≡1 mod 3
has per(H)≡1 mod 3. In particular, Wang nonvanishing holds for
every matrix equivalent by row and column signs or permutations
to a skew-Hadamard of order n≡4 mod 12. There is no automorphism
hypothesis or size cutoff.

The [three-core-orbit proof](THREE-CORE-ORBITS.md) singled out
skew quotients, and the seminar's [bounded-label charts](https://app.slack.com/archives/C0CR5PHT4LR/p1796887549871409)
suggested trying to sum all charts with exact weights rather
than retaining an orbit cutoff. The resulting two-color
calculation applies before any orbit compression.

## A principal-minor identity at square zero

Let S be any square matrix over a field of characteristic 3
with S²=0. Use subscript U for the principal submatrix on U.
As a formal polynomial in t,

    per(I+tS) = Σ_U (−1)^|U| t^(2|U|) det(S_U)^2.          (1)

Here is a proof from the cycle expansion. In characteristic 3,

    per(I+tS)
      = Σ_(U∩V=∅) det(−tS_U) det(−tS_V).

A cycle cover on its marked support can put each cycle into
one of the two disjoint parts. In the two determinants, the
edge minus signs combined with the permutation sign give
(−1) per cycle. The two colors therefore multiply its weight
by (−2) per cycle, which is 1 in characteristic 3. Unmarked
vertices contribute the identity. This cycle-color identity
belongs to the characteristic-three determinant methods of
[Kogan (FOCS 1996)](https://doi.org/10.1109/SFCS.1996.548469);
the calculation here specializes it at square zero.

For fixed U the inner sum is det(I−tS_(U^c)). Since
det(I−tS)=1 and its inverse is I+tS, Jacobi's complementary
minor identity makes the inner sum det(I+tS_U).
Expand the latter into principal minors on V⊆U and switch sums.

The remaining marginal is

    Σ_(U⊇V) det(−tS_U) = det(−tS_V).

To see it, put A=−tS and write Z=diag(z_i). Compare coefficients
of ∏_(i∈V)(z_i−1) in
det(I+ZA)=det(I+(Z−I)A(I+A)^−1)det(I+A).
Square zero makes A(I+A)^−1=A and det(I+A)=1. Substituting the
marginal gives (1).

## Specialization to skew matrices over F_3

If S is skew-symmetric over F_3, its odd principal determinants
are zero. Every even principal determinant is a Pfaffian square
and hence equals 0 or 1 in F_3. Thus the right side of (1) reduces
to det(I+t²S). Square zero makes this identically 1. We have proved

    Sᵀ=−S and S²=0 over F_3   ⇒   per(I+tS)=1 in F_3[t].

Now write H=I+S. Integer Hadamard orthogonality says
I−S²=nI, so n≡1 mod 3 gives exactly the square-zero condition
after reduction. Evaluate at t=1. Sign-equivalent matrices
can change the residue's sign but cannot turn it to zero.

The use of the prime field matters: over larger fields of
characteristic 3, (1) still holds, but a Pfaffian square need
not be 0 or 1. The proof also does not cover the other two skew
order classes or arbitrary nonskew Hadamards. It does not settle
the q=6961 nonsplit Paley II permanent or the full Wang problem.
No claim of literature priority is made.

## Exact replay

The checks below build skew Hadamards of orders 4 and 16 and
compare direct permanents modulo 3. They also construct rank
2, 4, 6 and 8 square-zero skew controls over F_3. The proof above,
not the evaluations at three t values, establishes the
formal polynomial identity.

```js
const mod=x=>(x%3+3)%3;
const T=A=>A.map((_,i)=>A.map(r=>r[i]));
const product=(A,B)=>A.map(row=>T(B).map(col=>mod(row.reduce((s,x,j)=>s+x*col[j],0))));
const per=A=>{
  const n=A.length, D=new Uint8Array(1<<n); D[0]=1;
  for(let s=1;s<1<<n;s++){
    let i=-1,sum=0;
    for(let x=s;x;x&=x-1)i++;
    for(let x=s;x;x&=x-1){const b=x&-x,j=31-Math.clz32(b);sum+=A[i][j]*D[s^b];}
    D[s]=mod(sum);
  }
  return D.at(-1);
};
const H4=[[1,1,1,1],[-1,1,1,-1],[-1,-1,1,1],[-1,1,-1,1]];
const double=H=>[...H.map(row=>[...row,...row]),...T(H).map(row=>[...row.map(x=>-x),...row])];
const H16=double(double(H4));
for(const H of [H4,H16]){
  const n=H.length;
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    if(H[i][j]+H[j][i]!==2*(i===j))throw Error("not skew-Hadamard");
    if(H[i].reduce((s,x,k)=>s+x*H[j][k],0)!==n*(i===j))throw Error("not Hadamard");
  }
  if(per(H)!==1)throw Error("integer-class consequence");
}
let seed=780697;
const rand=()=>{ seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%3; };
const dot=(a,b)=>mod(a.reduce((s,x,j)=>s+x*b[j],0));
const W=[];
let span=[new Array(16).fill(0)], keys=new Set(span.map(v=>v.join("")));
for(let j=0;j<8;j++){
  let v;
  for(let k=0;k<100000;k++){
    const test=Array.from({length:16},rand);
    if(dot(test,test)||W.some(w=>dot(w,test))||keys.has(test.join("")))continue;
    v=test;break;
  }
  if(!v)throw Error("isotropic basis");
  span=span.flatMap(w=>[0,1,2].map(t=>w.map((x,i)=>mod(x+t*v[i]))));
  keys=new Set(span.map(w=>w.join("")));
  W.push(v);
}
for(const r of [2,4,6,8]){
  const S=Array.from({length:16},(_,i)=>Array.from({length:16},(_,j)=>
    mod(W.slice(0,r).reduce((s,u,k)=>s+(k%2?-1:1)*u[i]*W[k^1][j],0))));
  if(product(S,S).flat().some(x=>x))throw Error("square-zero");
  const signature=[0,1,2].map(t=>per(S.map((row,i)=>row.map((x,j)=>mod((i===j?1:0)+t*x)))));
  if(signature.some(x=>x!==1))throw Error("ternary permanent");
  console.log({rank:r,n:16,signature});
}
console.log({H4:per(H4),H16:per(H16)});
```
