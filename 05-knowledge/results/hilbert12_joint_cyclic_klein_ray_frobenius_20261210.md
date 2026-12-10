# The joint Frobenius law of equal-discriminant carry tables

**Result.** Put the cyclic \(C_{p^2}\) and vector \(C_p^2\) tables on the same \(p^2\)-by-\(p^2\) marked ray board, identifying symbols by their two base-\(p\) digits. In phase order \(p^2\) the character group of their common field, over the common diagonal base, is
\[
 (C_{p^2})^{n^2-4n+2p+2}\times C_p,\qquad n=p^2.
\]
For \(p=2\) the two fields in [the equal-discriminant collision](https://app.slack.com/archives/C0CR5PHT4LR/p1796923019522739) therefore meet in \(C_4^6\times C_2\), and their compositum has group \(C_4^7\times C_2\). More than separate densities hold: at every prime unramified in the pair, residue degree at most two in the cyclic table field implies residue degree at most two in the Klein table field. The converse fails with density \(1/128\).

## Both symbol views impose exactly one carry law

Use [the multiview Smith construction](https://github.com/eliottcassidy2000/math/commit/963f49818bf7a84e3ff729b8feb883d1af2a0ca8), or [the actual tame ray-field board](https://github.com/eliottcassidy2000/math/commit/4493cd2fa4bcbdda58c9ac44f012557da8ec42e4). Meeting the two three-view fields is equivalent to imposing the row view, column view, and **both** symbol views. Compute the integral row cokernel of this four-part incidence.

In its \(\mathbb Q/\mathbb Z\) dual, normalize the four functions at zero, splitting off the three constants. Eliminate the row and column functions by setting the other input to zero. With \(u,v\) the cyclic and vector symbol functions, respectively, and \(w=u+v\), the normalized equation is
\[
 w(x+_{\rm vec}y)-w(x)-w(y)
 +u(x+_{\rm cyc}y)-u(x+_{\rm vec}y)=0.
\]
Write the inputs in low and high digits \((a,b),(c,d)\). The vector sum reduces both digit sums independently; the cyclic sum advances the high digit by one exactly when \(a+c\ge p\).

Pairs with one low digit zero force \(w(a,b)=A(a)+B(b)\), with \(B\) additive of order dividing \(p\). Low additions without carry force \(A(a)=aA(1)\) for representatives \(0,\ldots,p-1\). For each carry, write \(s=a+c-p\) and let \(h=b+d\bmod p\). The equation is now \(u(s,h+1)-u(s,h)=pA(1)\). This holds at exactly the low digits \(s=0,\ldots,p-2\), with arbitrary high \(h\). Hence \(p^2A(1)=0\). In those low rows \(u\) is determined by its initial value and this step, while \(u(p-1,h)\) is completely free. There are \(p-2+p=2p-2\) free normalized initial values (the value at \((0,0)\) is fixed), and there is no further condition. Conversely all these choices give solutions.

The integer cokernel therefore has free part of rank \(2p+1\) and torsion \(C_{p^2}\times C_p\). Its row rank is \(4n-2p-1\), so the kernel of its incidence over the phase ring with \(n^2\) columns has the displayed group. This is an arithmetic comparison on the **same marked board**, not just a comparison of abstract groups.

## The two residue-degree tests are nested for \(p=2\)

Write \(F_C,F_V\) for the fields and \(B\) for their common base. The two individual groups are \(C_4^7\) and \(C_4^6\times C_2^2\). The meet result gives index two in each. On characters \(C_4^7\) is a direct summand of the ambient free phase module over \(\mathbb Z/4\): an embedding of a free module is injective modulo two, since a vector with a unit coefficient mapping to an even vector would give a nonzero vector in the kernel after doubling. Thus a unit minor exists. It follows that the compositum character sum, and hence its dual group \(G\), is \(C_4^7\times C_2\).

The kernel \(K_C\) of \(G\to\operatorname{Gal}(F_C/B)\) has order two and is not in \(2G\), since the quotient is free. The kernel \(K_V\) lies in \(2G\), since the quotient has one fewer order-four factor. For relative Frobenius \(g\), its projection has order dividing two iff \(2g\) lands in the corresponding kernel. Since \(K_C\cap2G=0\) and \(K_V\subset 2G\), the tests are nested. By [Chebotarev equidistribution](https://www.jmilne.org/math/CourseNotes/CFT.pdf) the smaller event has density \(|G[2]|/|G|=1/128\), and the larger has twice this density. The joint condition is stronger than the two separate densities. As another check, complete splitting in both has density \(1/32768\), and complete splitting in exactly one specified field also has density \(1/32768\).

## Replay of the integral carry factors

The replay directly builds the four incidence blocks and eliminates mod \(p^2\), then mod \(p\) on the divided residual. The analytical rational rank shows the two nonunit factors are exactly \(p,p^2\), not just that two factors were seen modulo \(p\).

```js
function smithTwo(p){
 const n=p*p, I=Array.from({length:n},(_,i)=>i);
 const plus=(a,b)=>(a%p+b%p)%p+p*((Math.floor(a/p)+Math.floor(b/p))%p);
 let A=Array.from({length:4*n},()=>Array(n*n).fill(0));
 for(const i of I)for(const j of I){
  for(const r of [i,n+j,2*n+(i+j)%n,3*n+plus(i,j)])A[r][i*n+j]=1;
 }
 function strip(A,m){
  const unit=x=>x%p!==0;
  let r=0, cols=A[0].length;
  for(let j=0;j<cols;j++){
   let i=r;while(i<A.length&&!unit(A[i][j]))i++;if(i===A.length)continue;
   [A[i],A[r]]=[A[r],A[i]];let inv=1;while(inv*A[r][j]%m!==1)inv++;
   for(let c=j;c<cols;c++)A[r][c]=A[r][c]*inv%m;
   for(i=r+1;i<A.length;i++){const u=A[i][j];if(u)for(let c=j;c<cols;c++)A[i][c]=(A[i][c]+m*m-u*A[r][c])%m;}
   r++;
  }
  return [r,A.slice(r).map(a=>a.map(x=>x/p))];
 }
 const [r,B]=strip(A,n), [s]=strip(B,p), rational=4*n-2*p-1;
 if(r!==rational-2||s!==1)throw Error([p,r,s,rational]);
}
for(const p of [2,3,5])smithTwo(p);
```
