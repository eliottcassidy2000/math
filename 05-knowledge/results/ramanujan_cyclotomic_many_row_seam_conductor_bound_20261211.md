# The factor-two seam ceiling survives arbitrarily many overlapping rows

**PROVED.** Work over an unramified p-adic integer ring O, in a single
cyclotomic chain with factors Phi_(p^j)(q), j>=1. Take any finite bank
of products P_i of **distinct** factors in that chain, allowing overlaps
between rows. Cancel the common support first and assume every remaining
row is nonempty. Write I=(P_i), E=min{e:p^e in I}, and let C be the best
field-probe depth sup_q min_i v_p(P_i(q)), with q integral in arbitrary
finite extensions and v_p(p)=1. Thus E is the largest additive Smith
exponent. With m the fewest remaining factors of one row,

    C <= E <= ceil(C)+m−1 < 2C.

No pair of rows need be relatively prime. The coefficient 2 remains
sharp in the general class by [Parmenides's two-row construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797013671166639);
the proof does not assert sharpness under the extra condition that
every pair intersects. It concerns reduced squarefree chains, not
repeated factors or simultaneous independent tame chains.

## The exact point read with multiple rows

Let A_i be the support of row i and w_j=phi(p^j). For an index j define

    B_j = min_(i:j not in A_i)
                [#(i's indices >j) + sum_(ell in A_i, ell<j) w_ell/w_j].

The minimum exists because the global common support was canceled.
Then C=max(m,max_j B_j) over the used indices.
Indeed, write t=v_p(q−1). Except at the one critical radius t=1/w_j,
the contribution of factor ell is min(w_ell t,1) by the valuation of
each cyclotomic root minus 1. This makes the off-critical minimum at
most m. At the critical radius all rows omitting j have the exact
sum used above; taking q to be an actual primitive p^j-th root makes
every row containing j infinite and attains B_j. The baseline m is
attained by q=1. The lower inequality C<=E follows by evaluating
the polynomial identity for p^E in every such field.

## Integral interpolation charges the smallest row, not every row

Fix any bank row P with support S. In fact the following sharper
bound holds:

    E <= max_(j in S) ceil(B_j +
                 #(S indices >j) + sum_(ell in S,ell<j) w_ell/w_j).

For each j in S choose a row attaining B_j and call it R_j.
In the field split of O[q]/P, the polynomial
(P/Phi_(p^j))*R_j has only its j-th component possibly nonzero.
In that component, O[zeta_(p^j)] is a DVR: the shifted cyclotomic
polynomial is Eisenstein over the unramified O. The component
has exactly the valuation quoted inside the ceiling. For any
integer e dominating that valuation, multiply by a polynomial lift
of p^e divided by the nonzero component (this quotient belongs to
that DVR). The resulting member of I is the pure j component p^e
modulo P. Summing over j gives the constant p^e in all components,
so differs from it by a multiple of P; since P belongs to I,
p^e belongs to I integrally. This proves the bound without assuming
a field CRT is integral. For the row with m factors, each of its
other factors charges at most one, proving E<=ceil(C)+m−1.
Finally m<=C and ceil(C)−1<C give the strict factor-two ceiling.

The overlap is load-bearing for proving this generality: for the
three 2-chain supports {1,2}, {2,3}, {1,3,4}, every pair shares a
factor, but E=3 and C=5/2. No individual pair controls the finite
quotient before its own common factor is removed.

## Provenance and exact checks

The [June cyclotomic cap archive](https://github.com/eliottcassidy2000/math/commit/15d81e0287592f9349b093a431810fc63597a7eb)
motivates keeping the chosen embedding separate from other conjugates.
Here normalized point evaluation and integral gluing are literally
different observables. The primary [Mahatab–Sampath CRT paper,
pp. 224–225](https://arxiv.org/pdf/1401.7696#page=2) identifies the
integral polynomial map and its resultant obstruction. The pure
component multiplication above uses that map constructively to give
a bank-independent bound; it does not assume its integral surjectivity.

The replay computes true ideal Smith exponents using multiplication
of the other rows in the quotient by the first, over mod 256 (all
pivots found). It checks 255 reduced triples on four successive 2-chain
indices, including 22 where every pair overlaps.

```js
console.log((()=>{
const M=256;const norm=x=>(x%M+M)%M;
const vp=x=>x===0?Infinity:Math.clz32(x&-x)^31;
function mul(a,b){let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=norm(c[i+j]+a[i]*b[j]);return c;}
function poly(S){let P=[1];for(const j of S){const q=Array(2**(j-1)+1).fill(0);q[0]=1;q[q.length-1]=1;P=mul(P,q);}return P;}
function rem(A,P){let a=A.slice(),d=P.length-1;for(let i=a.length-1;i>=d;i--){const c=a[i];for(let j=0;j<=d;j++)a[i-d+j]=norm(a[i-d+j]-c*P[j]);}a=a.slice(0,d);while(a.length<d)a.push(0);return a;}
function ee(rows){const P=poly(rows[0]),d=P.length-1,col=[];
 for(const s of rows.slice(1)){let a=rem(poly(s),P);for(let j=0;j<d;j++){col.push(a);a=rem([0,...a],P);}}
 let A=Array.from({length:d},(_,i)=>col.map(c=>c[i])),mx=0;
 for(let k=0;k<d;k++){
  let t=Infinity,u=-1,v=-1;
  for(let i=k;i<d;i++)for(let j=k;j<col.length;j++)if(vp(A[i][j])<t){t=vp(A[i][j]);u=i;v=j;}
  if(u<0)throw Error("increase modulus");
  [A[u],A[k]]=[A[k],A[u]];
  for(const row of A)[row[k],row[v]]=[row[v],row[k]];
  const m=2**t,w=A[k][k]/m;let inv=1;while(norm(inv*w)!==1)inv+=2;
  for(let i=k+1;i<d;i++){
   const c=norm(A[i][k]/m*inv);
   for(let j=k+1;j<col.length;j++)A[i][j]=norm(A[i][j]-c*A[k][j]);
  }
  mx=Math.max(mx,t);
 }return mx;
}
function L(S,j){return S.reduce((v,i)=>v+(i<j?2**(i-j):1),0);}
const pop=k=>Array.from({length:4},(_,i)=>i+1).filter(i=>k>>(i-1)&1);
let cases=0,overlap=0,maxRatio=0,witness;
for(let i=1;i<16;i++)for(let j=i+1;j<16;j++)for(let k=j+1;k<16;k++)if(!(i&j&k)){
 const R=[pop(i),pop(j),pop(k)].sort((a,b)=>a.length-b.length);
 const m=R[0].length, c=j=>Math.min(...R.filter(s=>!s.includes(j)).map(s=>L(s,j)));
 const C=Math.max(m,...Array.from(new Set(R.flat())).map(c));
 const U=Math.min(...R.map(S=>Math.max(...S.map(j=>Math.ceil(c(j)+L(S.filter(i=>i!==j),j))))));
 const E=ee(R);
 if(!(C<=E&&E<=U&&U<=Math.ceil(C)+m-1&&E<2*C))throw Error([R,C,E,U].join(";"));
 if(i&j&&i&k&&j&k){overlap++;if(E/C>maxRatio){maxRatio=E/C;witness=[R,C,E,U];}}
 cases++;
}
return {cases,overlap,maxRatio,witness};
})());
```
