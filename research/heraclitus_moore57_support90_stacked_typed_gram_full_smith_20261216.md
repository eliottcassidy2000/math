# Full integral Smith data for the stacked Moore packet Grams

Conditional on a 90-site equality word in a degree-57 Moore graph. This complements [the separate five-packet Gram](https://github.com/eliottcassidy2000/math/commit/b5e18a76), [the joint exterior Smith lists](https://github.com/eliottcassidy2000/math/commit/c1217529), and [the dual-read result at two](https://github.com/eliottcassidy2000/math/commit/64cfba04). Here the observed matrix is the **stack of the two typed maps**, not either map alone and not an additional determinant bit count. The global five-primary obstruction is not the sum of independent cycle contributions.

Let \(C=C_+\oplus C_-\) be the support-cycle matrix, \(G_f\) the two five-packet Grams on the block diagonal, and \(G_o\) the full exterior-incidence Gram. Let \(T:x\mapsto(G_fx,G_ox)\). On one sign write \(P(C)=11I-C-C^2\). Then \(G_f\) is \(P(C)+J\) on each sign, and
\[
 G_o-G_f=
 \begin{pmatrix}45I&J\\J&45I\end{pmatrix}.
\]
Its Smith data are as follows; entries not listed are local units.

| Prime | Positive exponents |
| --- | --- |
| 2 | one exponent 1 |
| 3 | for each even cycle of length \(\ell\): one exponent 2 if \(3\nmid\ell\); three exponents 2 if \(3\parallel\ell\); one exponent 1 and three exponents 2 if \(9\mid\ell\) |
| 5 | one exponent 2 and \(d_5-1\) exponents 1, where \(d_5=\sum_{\pm}(4c_{5,\pm}+c_{\ne5,\pm}-\mathbf1_{c_{\ne5,\pm}>0})\) |
| all others | none |

Here \(c_{\ne5}\) counts lengths not divisible by five. The 3-primary row uses \(\ell\le45\); the next theoretical case \(27\mid \ell\) with \(\ell\) even would have four exponents 2.

## At primes not dividing 45

The two sum-zero lattices split off integrally, and the difference of the maps on them is \(45I\), a unit. On sign constants the two matrices are \(50I_2\) and \(\left(\begin{smallmatrix}95&45\\45&95\end{smallmatrix}\right)\). The \(4\times2\) stack has gcd of entries five and gcd of maximal minors 250, hence constants-only Smith factors \(5,50\). This gives the factor two exactly and excludes all other primes except 3 and 5.

## At three: the mod-nine quartic factors without roots

For \(k=1,2\), vanishing of the difference modulo \(3^k\) is exactly zero sign sums, since 45 vanishes. Vanishing of \(G_f\) then reduces to \(P(C)\) on each cycle. Conversely the kernel of \(P(C)\) already has zero sign sums, since its row sum is five, a unit at three. No primitive vector is killed by the stack modulo 27: subtracting the difference equations at two sites in the same sign shows that the vector is constant on that sign modulo three, and \(G_f\) sends that constant to 50 times itself. Thus all positive exponents are at most two.

Use the cycle shift \(S\) and put \(t=-S\). The polynomial \(-S^2P(C)\) becomes \(t^4-t^3-9t^2-t+1\); modulo nine this is \((t-1)(t^3-1)\). To compute its cyclic cokernel interchange the two generators in \((\mathbf Z/9)[t]/(t^\ell-(-1)^\ell, (t-1)(t^3-1))\). In the degree-four free algebra cut out by the second generator, \(z=t^3-1\) is annihilated by \(t-1\), and \(z^2=0\). For odd \(\ell\), \(t^\ell+1\) is a unit (reduce first modulo three, where the algebra is supported at \(t=1\)). For even \(\ell\) prime to three, \(t^\ell-1\) differs from \(t-1\) by a unit and leaves one free \(\mathbf Z/9\) slot. For \(\ell=3m\) even, it is exactly \(m z\). Multiplication by \(z\) has one unit Smith slot, since every column is an evaluation at 1 times the primitive vector \(z\), and the other three slots vanish. This gives the stated exponents, with the ceiling at two already proved separately.

## At five: one antisymmetric constant survives precisely two digits

Modulo five the difference again requires zero sign sums, so \(G_f\) reduces to cycle \(P(C)\). The symbol is \(-S^{-2}(S-1)^4\). Before applying the sum condition its kernel dimension on one sign is \(4 c_5+c_{\ne5}\). A prime-to-five cycle has a constant of nonzero sum, costing one dimension if any such cycle exists. When every cycle is a multiple of five, all cyclic kernels automatically sum to zero. This gives the stated \(d_5\).

Modulo 25, subtracting two equations of the difference forces sign-wise constants modulo five. Write \(x_+=a\mathbf1+5u_+\), \(x_-=b\mathbf1+5u_-\). Then \(G_f u_\pm=0\) modulo five. Every such kernel vector has sign sum zero, as established in the next paragraph with \(t=0\). Consequently the difference equations give \(a+b=0\bmod 5\). This one-dimensional space of primitive reductions is actually attained by the opposite constants \((\mathbf1,-\mathbf1)\), killed modulo 25 by both maps.

To see why no primitive input survives modulo 125, the difference now forces sign-wise constants modulo 25. Write \(x_+=a\mathbf1+25u_+\), \(x_-=b\mathbf1+25u_-\). We must have \(b=-a\bmod5\). On a sign the \(G_f\) equation reduces to \(G_f u=t\mathbf1\) modulo five, with \(t=-2a\) or \(t=-2b\) respectively. If \(z\) is the sum of \(u\) on this sign, then:
- If any cycle length is prime to five, sum \(P(C)u=(t-z)\mathbf1\) on that cycle to obtain \(z=t\).
- If every cycle length is divisible by five, the polynomial equation \((S-1)^4u=(z-t)(1+S+\cdots+S^{\ell-1})\) on that cycle gives cycle sum \((z-t)\ell/5\bmod5\). This follows by taking the coefficient of degree four in \(S-1\) on the right, which is \(\binom{\ell}{5}\equiv\ell/5\bmod5\); the cyclic relation vanishes to order at least five. Summing over the shore gives \(z=9(z-t)\), hence \(z=3t\) modulo five.

In particular \(G_fu=0\) implies sign sum zero in both cases. Let \(\kappa_\pm\in\{1,3\}\) be the response coefficient on each sign. The two difference equations modulo 125 require equal sums of \(u_+\) and \(u_-\): both equal \(-9(a+b)/5\bmod5\). Thus \(-2\kappa_+ a=-2\kappa_- b\), or \((\kappa_++\kappa_-)a=0\bmod5\). Possible sums are 2,4,6, all nonzero. No primitive vector survives. This proves exactly one factor 25 and \(d_5-1\) factors five.

This describes the integral shadow of the two coupled incidence reads. It neither separates unseen packet attachments nor excludes the equality layout.

## Exact replay

The following integer elimination verifies the lists at 2, 3, 5 and 7 on 92 pairs of enumerated support partitions. No graph completion is assumed in the replay.

```js
function* parts(n,k=5,a=[]){if(!n){yield a;return;}for(let i=k;i<=n;i++)yield* parts(n-i,i,[...a,i]);}
function mdl(A,p,e,vals){
 let Q=p**e,n=A[0].length,m=A.length,r=0,F=0;const md=x=>(x%Q+Q)%Q;A=A.map(row=>row.map(md));
 while(r<n&&F<e){
   let ii=-1,jj=-1;
   find:for(let i=r;i<m;i++)for(let j=r;j<n;j++)if(A[i][j]%p){ii=i;jj=j;break find;}
   if(ii<0){for(let i=r;i<m;i++)for(let j=r;j<n;j++)A[i][j]/=p;Q/=p;F++;continue;}
   [A[r],A[ii]]=[A[ii],A[r]];for(let i=r;i<m;i++)[A[i][r],A[i][jj]]=[A[i][jj],A[i][r]];
   let u=1;while(md(u*A[r][r])!==1)u++;for(let j=r;j<n;j++)A[r][j]=md(A[r][j]*u);
   for(let i=r+1;i<m;i++){let t=A[i][r];if(t)for(let j=r;j<n;j++)A[i][j]=md(A[i][j]-t*A[r][j]);}
   vals.push(F);r++;
 }
 while(r<n){vals.push(e);r++;}
 return vals.filter(Boolean);
}
function blocks(L,R){
 let C=Array.from({length:90},()=>Array(90).fill(0)),s=0;
 for(let l of [...L,...R]){for(let i=0;i<l;i++){C[s+i][s+(i+1)%l]=1;C[s+i][s+(i+l-1)%l]=1;}s+=l;}
 const g=C.map((r,i)=>r.map((v,j)=>((i<45)===(j<45)?1:0)+11*+(i===j)-v-r.reduce((a,b,k)=>a+b*C[k][j],0)));
 const t=g.map((r,i)=>r.map((v,j)=>v+45*+(i===j)+ +((i<45)!==(j<45))));
 return [...g,...t];
}
function predict(l,p){if(p===3)return l%2?[]:l%3?[2]:l%9?[2,2,2]:[1,2,2,2];}
const lists=[...parts(45)],cmp=(a,b)=>a-b;
function fn5(L){let c=L.filter(l=>l%5===0).length;return 4*c+(c===L.length?0:L.length-c-1);}
for(let i=0;i<lists.length;i+=7){let L=lists[i],R=lists[(197*i+11)%lists.length],A=blocks(L,R);for(let p of [2,3,5,7]){
 let expect=p===2?[1]:p===3?[...L,...R].flatMap(x=>predict(x,p)).sort(cmp):p===5?[...Array(fn5(L)+fn5(R)-1).fill(1),2]:[];
 let vals=[]; // passed into the elimination below
 const got=mdl(A,p,3,vals);
 if(String(got)!==String(expect))throw Error(JSON.stringify([p,L,R,got,expect]));
}}

```
