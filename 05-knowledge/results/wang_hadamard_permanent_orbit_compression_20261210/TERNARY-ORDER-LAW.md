# The modulo-3 law for every Hadamard matrix

**Wang sector.** Every real sign Hadamard H of order n has

    per(H)² ≡ 1  (mod 3) if n≡1 mod 3,
    per(H)  ≡ 0  (mod 3) if n≡0 or 2 mod 3.

Thus Wang nonvanishing holds for **every** Hadamard of order
4 mod 12, without the skew assumption of [the previous result](SKEW-MOD3.md).
The other two congruence classes are uniformly blind modulo 3;
this does not assert that their integer permanents vanish.

The nonzero assertion is an immediate consequence of the
classical squared-permanent formula of
[Kogan, FOCS 1996](https://doi.org/10.1109/SFCS.1996.548469).
The signed formula and singular endpoint are made explicit below.
The [two-mark divided-difference discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796887838531699)
suggested looking for a sign reading rather than just a squared
certificate. No priority claim is made.

## A signed determinant reading on the nonblind class

In F_3, let Q be orthogonal. There is a diagonal sign matrix D
for which Q+D is invertible, and **every** such D gives

    per(Q) = (−1)^n det(Q+D).

To find D, start with zero diagonal shift. Replace each zero
by +1 or −1 in turn, keeping the determinant nonzero. The
determinant is affine in the entry being replaced, so at least
one of the two choices works.

Here is the identity. Replace Q by V=DQ, so V+I is invertible,
and set S=(V−I)(V+I)^−1. Then S is skew, V=(I+S)(I−S)^−1,
and det(V)=1. Write δ=det(I−S)=det(I+S). The characteristic-three
two-color identity is

    per(V) = (−1)^n Σ_J det(V_J) det(V_(J^c))
           = (−1)^n Σ_J det(V_J)^2.

The first equality colors each cycle in two ways (the determinant
sign and 2^{number of cycles} give the total sign (−1)^n).
The second is Jacobi's identity and V^−1=Vᵀ. For each J, mix
rows of V on J with rows of I on J^c and multiply on the right
by I−S. This gives det(V_J)=det(I+E_J S)/δ, where E_J is the
diagonal sign matrix + on J and − off J.

Averaging the square of the multilinear expansion of
det(I+E_J S) over all signs eliminates cross terms. Hence

    per(V) = δ^−2 Σ_W det(S_W)^2.

In F_3 a skew principal determinant is a Pfaffian square, hence
0 or 1. The sum is therefore det(I+S)=δ, giving per(V)=δ^−1.
Since det(I+V)=2^n/δ, undoing the sign matrix gives the formula.
For H at n≡1 mod 3, reduce H modulo 3 and take Q=H. For n>2
the Hadamard order is divisible by 4, so the signed formula is
simply per(H)≡det(H+D) mod 3. The greedy procedure uses at
most 2n determinant tests.

## The q=6961 Paley II case is now certified

For every Paley II field q≡1 mod 12, the order n=2(q+1)
is 4 mod 12. In the symmetric doubling convention
H=C⊗A₂+I⊗K₂ of [the nonsplit lift note](NONSPLIT-LIFT-SMITH.md),
the signed residue is **−1**. In fact take the sign matrix
D=I⊗diag(−1,1). Over F_3 the conference C has eigenvalues
+1 and −1, each with multiplicity (q+1)/2, from its
integer characteristic polynomial (T²−q)^((q+1)/2).
The two blocks of H+D at these eigenvalues have determinants
−1 and −5≡1 respectively, using the displayed A₂,K₂ of that
convention. Since (q+1)/2 is odd, det(H+D)=−1 in F_3.
This applies in particular at q=6961, order 13924.

Thus the previously remaining case in the bounded two-orbit
census is **nonzero as an integer**, even though its specific
mod-59² residue remains unknown. There is no need to compute
that higher residue in order to certify the matrix for Wang.

## Why the other two order classes are blind

For an orthogonal U over a field of characteristic 3, let
U^[3] denote entrywise cubing. Kogan's formula is

    per(U)^2 = det(U+U^[3]) det(−U).                    (1)

If H has n≡2 mod 3, adjoin i with i²=−1 and put U=iH.
Then U is orthogonal and U^[3]=−U. Formula (1) gives zero.

Suppose instead n≡0 mod 3, and let A be H reduced to F_3.
Then AAᵀ=AᵀA=0. The row and column spaces are totally
isotropic, so rank A≤n/2. A rank-r factorization A=XYᵀ
gives the permanent as a sum over r multiplicities totaling n,
with each term divisible by the product of their factorials:
expand the r colors of the edges, then permute targets of each
color. If r<n/2 one multiplicity is at least 3 in every term,
so the permanent vanishes.

At rank r=n/2, take A=XYᵀ with X,Y full column rank.
Choose dual isotropic complements X',Y' with XᵀX'=YᵀY'=I.
For example, first pick X' with the indicated pairing, then
subtract (1/2)X(X'ᵀX') to kill its Gram matrix, and likewise
for Y'. For B=X'Y'ᵀ, we have BBᵀ=0 and
ABᵀ+BAᵀ=XX'ᵀ+X'Xᵀ=I. Thus C(t)=A+tB satisfies
C(t)C(t)ᵀ=tI, and det C(t)=ε t^r with ε²=1.
Adjoin √t to F_3(t) and apply (1) to U=C(t)/√t.
Using entrywise cubing,

    tC(t)+C(t)^[3] = (1+t)(A+t²B),
    per C(t)^2
      = t^(−n) det(tC(t)+C(t)^[3]) det C(t)
      = t^r(1+t)^n.

This is an identity of polynomials. Its constant term is zero
for n>0, so per(A)=0, including the maximal-rank endpoint.

## Check on the squared identity

The same signed average above gives
per(V)=δ^−2 Σ_W det(S_W)^2 over any characteristic-three
field, without replacing the squares by themselves.
For T=S^[3], each summand is pf(S_W)pf(T_W).
Their sum is, up to the common sign (−1)^(n(n−1)/2), the
Pfaffian of the skew block matrix [[S,I],[−I,−T]]:
expand by the cross-identity edges, which leave the same W
in each half. Squaring gives det(I−ST). Thus
per(V)^2=det(I−ST)/δ^4. On the other hand,

    (I−S)(V+V^[3])(I−T) = 2(I−ST).

Taking determinants gives exactly (1), since det(−V)=(−1)^n
and det(I−T)=δ³. A sign matrix making V+I invertible always
exists by the same affine argument, and its signs cancel out
from both sides of (1).

## Replay

The script checks the signed formula against exact subset DP
on 144 orthogonal matrices over F_3, tests every diagonal sign
in the small charts, and verifies Hadamard controls of orders
4, 8, 12 and 16. These checks are illustrative; the proofs
above do not use finite enumeration.

```js
const m=x=>(x%3+3)%3;
const per=A=>{const n=A.length,D=new Uint8Array(1<<n);D[0]=1;
  for(let s=1;s<1<<n;s++){
    let i=-1,sum=0;for(let x=s;x;x&=x-1)i++;
    for(let x=s;x;x&=x-1){let b=x&-x,j=31-Math.clz32(b);sum+=A[i][j]*D[s^b];}
    D[s]=m(sum);
  }return D.at(-1);
};
const det=A=>{
  A=A.map(row=>row.map(m));let d=1;
  for(let i=0;i<A.length;i++){
    let k=i;while(k<A.length&&!A[k][i])k++;
    if(k===A.length)return 0;
    if(k!==i){[A[i],A[k]]=[A[k],A[i]];d=-d;}
    const x=A[i][i];d=m(d*x);
    for(let j=i+1;j<A.length;j++){const c=m(A[j][i]*x);for(let l=i;l<A.length;l++)A[j][l]=m(A[j][l]-c*A[i][l]);}
  }
  return m(d);
};
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0);
const check=(A,c)=>{if(A.some((a,i)=>A.some((b,j)=>m(dot(a,b))!==m(c*(i===j)))))throw Error("Gram");};
const select=A=>{
  let B=A.map(r=>[...r]);
  for(let i=0;i<B.length;i++){
    B[i][i]++;
    if(!det(B))B[i][i]-=2;
    if(!det(B))throw Error("both signs zero");
  }
  return m((-1)**B.length*det(B));
};
let seed=110219;
const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%3;};
for(let n=1;n<=12;n++)for(let k=0;k<12;k++){
  let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
  for(let s=0;s<8;s++){
    let v=Array.from({length:n},rand),q=m(dot(v,v));if(!q)continue;
    A=A.map(r=>{let f=m(2*q*dot(r,v));return r.map((x,j)=>m(x-f*v[j]));});
  }
  check(A,1);const a=per(A);
  if(!a||a!==select(A))throw Error("orthogonal sign");
  if(n<=6)for(let bits=0;bits<1<<n;bits++){
    const d=det(A.map((r,i)=>r.map((v,j)=>v+(i===j?(bits>>i&1?1:-1):0))));
    if(d&&m((-1)**n*d)!==a)throw Error("diagonal coherence");
  }
}
const syl=k=>{let A=[[1]];for(let j=0;j<k;j++)A=[...A.map(r=>[...r,...r]),...A.map(r=>[...r,...r.map(x=>-x)])];return A;};
const q=11, square=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
const H12=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>
  i===j?1:i===0?1:j===0?-1:square.has((i-j+q)%q)?1:-1
));
const rows=[syl(2),syl(3),H12,syl(4)].map(H=>{
  const n=H.length;check(H,n);const p=per(H);
  if((p!==0)!==(n%3===1))throw Error("trichotomy");
  return {n,perMod3:p,selectedSign:n%3===1?select(H):null};
});
console.log({orthogonalControls:144,rows});
```
