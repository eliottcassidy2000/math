# The full first-cofactor law over F_3

For every real sign Hadamard H, its unsigned permanental cofactor
at position (i,j) satisfies

    per(H without row i and column j) ≡ per(H) H_ij  (mod 3).

In both blind order classes, n≡0 and n≡2 mod 3, all first
cofactors therefore vanish. In every order and for every
integer matrix E,

    per(H+3E) ≡ per(H) (1+3 Σ_ij H_ij E_ij)  (mod 9).

The formula isolates one marked coordinate rather than averaging
it away, in the spirit of the seminar's
[one marked versus full reader](https://app.slack.com/archives/C0CR5PHT4LR/p1796888092946279).
It extends [the order 8 mod 12 calculation](BLIND-TERNARY-JET.md)
and [the unpunctured order law](TERNARY-ORDER-LAW.md).
It does not give a universal nonzero residue in either blind class.

## A marked version of Kogan's squared identity

Let U be orthogonal over any field of characteristic 3 and let
R be a diagonal sign matrix which negates just coordinate k.
Write U^[3] for entrywise cubing and U_{k^c} for the principal
puncture. Then

    per(U_{k^c})² = det(U+R U^[3] R) det(−U).              (1)

To see this, first arrange for U+I invertible by row sign
changes. Such a sign choice exists by the affine determinant
test in the [order law](TERNARY-ORDER-LAW.md).
Both sides of (1) are unchanged by this step: the punctured
permanent is squared, and the determinant factors acquire
the same sign. Put S=(U−I)(U+I)^−1 and δ=det(I−S).
Then S is skew and det U=1.

The two-color and complementary-minor identities now give

    per(U_{k^c}) = (−1)^(n−1) Σ_(J⊆k^c) det(U_J)det(U_(J+k)).

As in the unpunctured proof, write δ det(U_J)=det(I+E S)
for the sign matrix E that is positive on J, negative off J.
The second factor flips just the kth sign. The sum is half
the full sign sum because swapping that sign interchanges its
factors. Expanding in multilinear sign characters therefore yields

    per(U_{k^c}) = δ^−2 Σ_W (−1)^[k∈W] det(S_W)^2.        (2)

The marked sign weights exactly the Pfaffian of the principal
minor of T=R S^[3] R: pf(T_W)=(−1)^[k∈W]pf(S_W)^3.
Consequently squaring the sum in (2) gives det(I−S T) by the
same Pfaffian sum as for the unmarked identity. Finally,

    (I−S)(U+R U^[3] R)(I−T) = 2(I−S T),

and det(I−T)=δ³. Taking determinants gives (1).
Independent permutations of rows and columns can place any
chosen puncture on the diagonal before applying it.

Over F_3, det(S_W)²=det(S_W), so (2) is
δ^−2 det(I+R S)=δ^−1 det(U_{k^c}).
Here δ^−1=per(U) and det(U_{k^c})=U_kk because det U=1.
Undoing the row signs and separate row and column permutations
gives per(U without i,j)=per(U)U_ij.

## The two blind classes

If n≡2 mod 3, take U=iH with i²=−1 as in the unpunctured
test. U^[3]=−U, so the determinant in (1) is that of U−RUR,
which has rank at most 2 (it is supported on the marked row
and column). Thus the first cofactor vanishes. This proof
only needs H over F_3 with HHᵀ=−I, even if H has zero entries.
The stronger normalized-core pencil identity from the
previous note is not needed for this deduction.

If n≡0 mod 3, put A=H mod 3 and r=n/2. Rank below r is
already sufficient: the punctured matrix has size n−1,
larger than twice its rank, so the same rank-factorial
bound used for the full permanent applies.
For rank r, reuse the isotropic-complement deformation
C(t)=A+tB with C(t)C(t)ᵀ=tI and det C(t)=ε t^r.
Apply (1) to U=C(t)/√t. Writing C(t)_{k^c} for the
puncture, the powers of √t give

    per(C(t)_{k^c})²
      = t^(−n−1) det(tC(t)+R C(t)^[3] R) det C(t).

The determinant matrix is tA+RAR+t²B+t³RBR.
The columns of its first two summands lie in
im A + span(e_k), of dimension at most r+1, since R
only changes one output coordinate and multiplication on the
right does not alter the image. By column multilinearity at
least n−r−1=r−1 columns must supply factors t².
The displayed square therefore has t-adic order at least
2(r−1)+r−(n+1)=r−3, which is positive for n≥12.
Every Hadamard order in this branch is a positive multiple
of 12. Thus the punctured permanent vanishes at t=0.

Together with the orthogonal case and the ternary order
law this proves the stated formula at all orders. The
mod-9 result follows by multilinearity, retaining only
the terms with at most one entry from 3E. In the nonblind
class even the ratio per/det modulo 9 is independent of
the integer lift: the determinant cofactor matrix reduces
to det(H)H there.

## Replay

The script directly checks the cofactor formula on 70
orthogonal matrices over F_3, checks (1) on 90 orthogonal
matrices over F_9, and checks all first cofactors on
Hadamard controls of orders 4, 8, and 12.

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
const puncture=(A,i,j)=>A.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j));
let seed=902311;
const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%3;};
for(let n=2;n<=8;n++)for(let k=0;k<10;k++){
  let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
  for(let s=0;s<8;s++){
    const v=Array.from({length:n},rand),q=m(dot(v,v));if(!q)continue;
    A=A.map(r=>{const f=m(2*q*dot(r,v));return r.map((x,j)=>m(x-f*v[j]));});
  }
  check(A,1);const a=per(A);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)
    if(per(puncture(A,i,j))!==m(a*A[i][j]))throw Error("first cofactor");
}
const paley=q=>{
  const square=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
  return Array.from({length:q+1},(_,i)=>Array.from({length:q+1},(_,j)=>
    i===j?1:i===0?1:j===0?-1:square.has((i-j+q)%q)?1:-1));
};
for(const n of [4,8,12]){
  const H=paley(n-1);check(H,n);const b=per(H);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)
    if(per(puncture(H,i,j))!==m(b*H[i][j]))throw Error("Hadamard cofactor");
}
const add9=(a,b)=>m(a%3+b%3)+3*m(Math.floor(a/3)+Math.floor(b/3));
const neg9=a=>m(-(a%3))+3*m(-Math.floor(a/3));
const mul9=(a,b)=>{
  const [x,y,z,w]=[a%3,Math.floor(a/3),b%3,Math.floor(b/3)];
  return m(x*z-y*w)+3*m(x*w+y*z);
};
const pow9=(a,b)=>{let t=1;for(;b;b--)t=mul9(t,a);return t;};
const det9=A=>{
  A=A.map(r=>[...r]);let d=1;
  for(let i=0;i<A.length;i++){
    let k=i;while(k<A.length&&!A[k][i])k++;
    if(k===A.length)return 0;
    if(k!==i){[A[i],A[k]]=[A[k],A[i]];d=neg9(d);}
    const a=A[i][i];d=mul9(d,a);
    for(let j=i+1;j<A.length;j++){
      const c=mul9(A[j][i],pow9(a,7));
      for(let l=i;l<A.length;l++)A[j][l]=add9(A[j][l],neg9(mul9(c,A[i][l])));
    }
  }
  return d;
};
const per9=A=>{
  const n=A.length,dp=new Uint8Array(1<<n);dp[0]=1;
  for(let s=1;s<1<<n;s++){
    let i=-1;for(let z=s;z;z&=z-1)i++;
    for(let z=s;z;z&=z-1){const b=z&-z,j=31-Math.clz32(b);dp[s]=add9(dp[s],mul9(A[i][j],dp[s^b]));}
  }
  return dp.at(-1);
};
for(let n=2;n<=7;n++)for(let k=0;k<15;k++){
  let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
  for(let s=0;s<6;s++){
    const v=Array.from({length:n},()=>rand()+3*rand());
    const q=v.reduce((s,x)=>add9(s,mul9(x,x)),0);if(!q)continue;
    A=A.map(r=>{
      const ip=r.reduce((s,x,j)=>add9(s,mul9(x,v[j])),0),c=mul9(2,mul9(ip,pow9(q,7)));
      return r.map((x,j)=>add9(x,neg9(mul9(c,v[j]))));
    });
  }
  for(let k=0;k<n;k++){
    const B=A.map((r,i)=>r.map((x,j)=>{
      const y=pow9(x,3);return add9(x,(i===k)!==(j===k)?neg9(y):y);
    }));
    const a=per9(puncture(A,k,k));
    if(mul9(a,a)!==mul9(det9(B),det9(A.map(r=>r.map(neg9)))))throw Error("F9 square");
  }
}
console.log({F3Controls:70,F9Controls:90,HadamardOrders:[4,8,12]});
```
