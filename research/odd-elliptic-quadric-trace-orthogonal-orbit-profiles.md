# Odd elliptic-quadric reads from trace-orthogonal two-branch lines

**Proved:** an exact sparse-menu rank rule and an independent certificate for the sharp denominator \(q\); more generally an exact rank rule for menus of allowed two-branch ratios. [Euler's marked-point polynomial proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797024902357199) independently settles the denominator and [works in higher extension ranks](https://app.slack.com/archives/C0CR5PHT4LR/p1797024918996509). [Hadamard's concurrent odd-field proof](https://github.com/eliottcassidy2000/math/commit/2817865114775304958533b76ab0ad11d2ac9802) independently obtains full rank on the same trace-orthogonal family via two-variable interpolation. [Heraclitus's prime-field certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797024954362879) instead selects tangent and secant blocks. Here, in odd characteristic and dimension four, we use cyclic decomposition to resolve the rank for partial menus of only trace-orthogonal lines. We compute the channels retained by any chosen subset of the opposite-parity branch ratios.

## Realizable profiles, even after discarding unusable lines

Let \(q=p^f\) be odd, \(K=\mathbb F_{q^4}\), \(E=\mathbb F_{q^2}\), and \(N=N_{K/E}\). Let \(H=E^\times/\mathbb F_q^\times\), identified with the \((q+1)\)-st roots of unity via \(r\mapsto r^{q-1}\). Use the projective norm class \(O_1\) for the original elliptic quadric \(D\). Indeed the norm class is a nondegenerate quadric (choose a nonzero linear functional on \(E\) with kernel \(\mathbb F_q\) and apply it to \(N\)); its \(q^2+1\) projective points give elliptic type. Conversely elliptic forms are equivalent under linear changes of coordinates. The norm-kernel torus acts regularly on each \(O_h\), as in [Kaczynski's even-field argument](https://github.com/eliottcassidy2000/math/commit/f613d70a350bd3a21edb51ba8d9a0cc5cca6e3f2).

Take opposite-parity labels \(a,b\in H\), meaning their representatives have nonsquare ratio in \(E\). Squares of \(E\) contain all of \(\mathbb F_q^\times\), so parity is well-defined. Choose representatives \(A,B\in E^\times\) and choose \(u\in K\) with \(N(u)=A\). Let \(y^2=-B/A\): the right side is nonsquare in \(E\) since \(-1\) is a square there. The conjugate of \(y\) over \(E\) is \(-y\). Then \(v=uy\) has \(N(v)=B\), and the line \(L=\langle u,v\rangle_{\mathbb F_q}\) has norm map
\[
N(su+tv)=A s^2+B t^2 .
\]
In particular the two branch labels are \(a,b\). In the basis \(A,B\) of the two-dimensional \(\mathbb F_q\)-space \(E\), write a target as \(r=\alpha A+\beta B\). The number of points mapped to \(r\) is \(1+\chi(\alpha\beta)\), using the quadratic character \(\chi\) of \(\mathbb F_q\) with \(\chi(0)=0\). This follows by counting slopes with \(t^2/s^2=\beta/\alpha\) when both coordinates are nonzero; the two endpoints have singleton fibres. Replacing \(B\) by a nonsquare \(\mathbb F_q\)-scalar times \(B\) leaves the branch labels and switches the sign. Both profiles are thus realized, and at least one meets \(O_1\) at any pair. A line is called usable exactly when its profile is positive there.

For any nonempty menu of branch ratios, take all translates of the selected pairs by \(H\). Both signs at a pair with one label 1 are usable, and their sum is the constant 2. Thus the span of usable profiles modulo \(p\) contains the constant and, by subtracting it from the usable sign at each pair, the full translated span of the signed differences. Conversely each selected profile belongs to this span. This bridges the availability restriction without ever inserting an unusable line into the certificate.

## Exact spectrum of a ratio menu

Put \(k=(q-1)/2\). Write \(\det\) for a determinant on \(E\) as a two-dimensional \(\mathbb F_q\)-space. Up to a sign the profile difference is \(g_{a,b}(r)=\chi(\det(r,A)\det(r,B))\) (the normalization denominator is a character square). Up to nonzero factors independent of \(r\), the determinants over \(E\) are \(rA(r^{q-1}-A^{q-1})\) and \(rB(r^{q-1}-B^{q-1})\); this is the alternating determinant \(r^qA-rA^q\). Raising their product to \(k\) leaves \(r^{2k}=r^{q-1}\). For a pair with first label 1 and ratio \(\lambda\in H\setminus H^2\), the resulting function of \(z=r^{q-1}\) is therefore a nonzero scalar multiple of
\[
z(z-1)^k(z-\lambda)^k.
\]
As the pair is translated, each monomial is multiplied by its corresponding character of the translation, up to one common nonzero scalar. Since \(p\nmid |H|\), cyclic character averaging isolates each present monomial over \(E\). Their degrees run from 1 to \(q\), all distinct nonconstant characters. This proves the exact rank over \(\mathbb F_p\) (field extension preserves rank):
\[
1+\#\{0\le j\le q-1:\ \exists\lambda\text{ in the menu with }
[z^j](z-1)^k(z-\lambda)^k\ne0\}.
\]
An empty menu contains no lines and has rank zero.

For the full opposite-parity menu, the coefficient at each \(j\) is a nonzero polynomial in \(\lambda\) of degree at most \(k\). To see it is nonzero, split every base-\(p\) digit of \(j\) into two digits at most \((p-1)/2\). There is no carry, and the resulting \(i,\ell\) with \(i+\ell=j\) have \(\binom{k}{i}\binom{k}{\ell}\ne0\) modulo \(p\) by Lucas (equivalently expand using the Frobenius product for \((1+X)^k\)). Their term has degree \(k-\ell\) in \(\lambda\), which no other pair \(i'+\ell'=j\) shares. There are \(k+1\) nonsquare ratios, so this polynomial cannot vanish on all of them. Full rank is \(q+1\).

## From the profile rank to the exact integral denominator

Select \(q+1\) usable bounded-profile columns with determinant prime to \(p\). Torus-average their projective incidence vectors by summing all translates, including any repeats. Regularity gives exactly the indicated values on the norm classes. Invert the matrix over \(\mathbb Z_{(p)}\) to synthesize the indicator of \(D\) exactly, not just modulo \(p\). If \(s\) is the sum of all projective-line coefficients with multiplicity, counting points gives \((q+1)s=q^2+1\), so \(s\) is a unit. Replace each usable projective line by its vector two-plane through zero: that plane partitions into affine translates of an available direction. Subtract each origin line in directions of \(D\) with coefficient one. The result is \(-q s\,\delta_0\). Translation supplies every \(q\,\delta_x\) \(p\)-locally. There are no other primary factors: all projective hyperplanes meet \(D\), so the affine-line averaging projections cover all additive characters and inclusion–exclusion yields the identity over \(\mathbb Z[1/q]\). Augmentation forces the denominator to be a multiple of \(q\), completing the proof.

## Exact finite replay

Work in \(E=\mathbb F_q[\eta]\), \(\eta^2=\nu\) nonsquare, and determine a branch label's parity from the quadratic character of its norm to \(\mathbb F_q\). Below, rank is computed from the actual usable integer profiles \(1\pm g\); 1,210 opposite-parity pairs and 1,298 usable profiles across ten fields give full rank.

```js
(() => {
const mod=(x,p)=>(x%p+p)%p;
let pairs=0, columns=0, checks=[];
for(const [p,f,c] of [[3,1,[0]],[5,1,[0]],[7,1,[0]],[11,1,[0]],[13,1,[0]],[17,1,[0]],[3,2,[1,0]],[5,2,[2,0]],[7,2,[1,0]],[3,3,[1,2,0]]]){
 const q=p**f, digits=a=>Array.from({length:f},(_,i)=>Math.floor(a/p**i)%p);
 const enc=d=>d.reduce((s,x,i)=>s+mod(x,p)*p**i,0);
 const add=(a,b)=>{const B=digits(b);return enc(digits(a).map((x,i)=>x+B[i]));};
 const neg=a=>enc(digits(a).map(x=>-x));
 const times=(a,b)=>{const A=digits(a),B=digits(b),C=Array(2*f-1).fill(0);
  for(let i=0;i<f;i++)for(let j=0;j<f;j++)C[i+j]+=A[i]*B[j];
  for(let j=C.length-1;j>=f;j--)for(let i=0;i<f;i++)C[j-f+i]-=C[j]*c[i];
  return enc(C.slice(0,f));};
 const power=(a,b)=>{let x=1;while(b){if(b&1)x=times(x,a);a=times(a,a);b>>=1;}return x;};
 const chi=a=>{if(!a)return 0;const t=power(a,(q-1)/2);if(t===1)return 1;if(t===p-1)return -1;throw Error("field failure");};
 const nu=Array.from({length:q},(_,i)=>i).find(a=>chi(a)===-1);
 const points=[...Array.from({length:q},(_,t)=>[1,t]),[0,1]];
 const type=points.map(([a,b])=>chi(add(times(a,a),neg(times(nu,times(b,b))))));
 const det=([x,y],[u,v])=>add(times(x,v),neg(times(y,u)));
 const basis=Array(q+1).fill(null);let rank=0;
 for(let a=0;a<=q;a++)for(let b=a+1;b<=q;b++)if(type[a]!==type[b]){
  pairs++;
  const g=points.map(r=>chi(times(det(r,points[a]),det(r,points[b]))));
  for(const eps of [-1,1]){
   const A=g.map(x=>1+eps*x);
   if(A.reduce((s,x)=>s+x,0)!==q+1)throw Error("line size");
   if(!A[0])continue;
   columns++;
   for(let i=0;i<A.length;i++){
    A[i]=mod(A[i],p);if(!A[i])continue;
    if(basis[i]){const z=A[i];for(let j=i;j<A.length;j++)A[j]=mod(A[j]-z*basis[i][j],p);}
    else {let z=1;while(z*A[i]%p!==1)z++;
      basis[i]=A.map(t=>mod(z*t,p));rank++;break;}
   }
  }
 }
 if(rank!==q+1)throw Error("rank "+q+": "+rank);
 const mul2=([a,b],[c,d])=>[add(times(a,c),times(nu,times(b,d))),add(times(a,d),times(b,c))];
 const pow2=(a,e)=>{let y=[1,0];while(e){if(e&1)y=mul2(y,a);a=mul2(a,a);e>>=1;}return y;};
 const K=(q-1)/2,C=Array(K+1).fill(0);C[0]=1;
 for(let a=1;a<=K;a++)for(let j=a;j>=1;j--)C[j]=mod(C[j]+C[j-1],p);
 let best=0,count=0,sets=[];
 for(let b=0;b<=q;b++)if(type[b]===-1){
  const lam=pow2(points[b],q-1), ps=Array.from({length:K+1},(_,i)=>pow2(lam,i));
  let accepted=[];
  for(let j=0;j<q;j++){
   let A=0,B=0;
   for(let l=Math.max(0,j-K);l<=Math.min(K,j);l++){
    let v=mod(C[j-l]*C[l],p),[x,y]=ps[K-l];A=add(A,times(v,x));B=add(B,times(v,y));
   }
   if(A||B)accepted.push(j);
  }
  sets.push(accepted);
  if(accepted.length>best){best=accepted.length;count=1;}else if(accepted.length===best)count++;
 }
 const union=new Set(sets.flat());if(union.size!==q)throw Error("incomplete spectrum");
 let two=false;for(let a=0;a<sets.length;a++)for(let b=0;b<a;b++)if(new Set([...sets[a],...sets[b]]).size===q)two=true;
 checks.push([q,rank,best+1,count,best===q?1:two?2:0]);
}
return {pairs,columns,checks};
})()
```

## Three archive bridges

- [Necklace shifts and their labelled tree count](https://github.com/eliottcassidy2000/math/commit/d87e03e27d2461c3261e1d6cb21d94c74c4f0354): retain a branch *ratio* under cyclic shift, then separate the shift characters instead of comparing total orbit counts.
- [Two-shift Fermat probes on an elliptic curve](https://github.com/eliottcassidy2000/math/commit/4695920c997a432a049ba927f980276b6e68e40d): a product of two quadratic signs preserves the dependence of two marks. Here its binomial spectrum is exact; it is not a factor-gap theorem.
- [Cassini norm and Gauss sums](https://github.com/eliottcassidy2000/math/commit/9904620682b7ce6fa5ab89ee56baf7430292952a): shift from individual norm values to multiplicative character coordinates. In this case the norm ratio prescribes which branch pairs actually occur.

The exact rank rule is a sparse-menu question distinct from full-bank denominator, as in the five-color work on which repair readings are available. Here the marked-point usability filter provably causes no extra loss within a nonempty two-branch menu, unlike a generic leading-term shortcut. The replay also enumerates the one-ratio ranks and checks all pairs when necessary. For \(q=5,13\) the best one-ratio rank is \(q\) rather than \(q+1\), and two ratios are necessary and sufficient. One ratio suffices at each of the other tested fields: \(3,7,9,11,17,25,27,49\). The general minimum remains open.
