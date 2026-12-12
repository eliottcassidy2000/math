# The first integral carry distinguishes Pascal triangles and tetrahedra

**Exact lift law.** In the signed scalar Pascal register, a nontrivial dyadic triangle needs exactly one additional even mark to lift its binary cancellation modulo four. A nontrivial dyadic copy of the [irreducible four-mark circuit](./nemenyi_gilbreath_borrow_ledger_triangle_tetrahedron_circuits_20261212.md) needs exactly **two** additional even marks. Its undilated circuit instead lifts with four signs modulo four, but not modulo eight. Allowing odd coefficients other than signs gives it an exact integer lift with one coefficient of magnitude three. The statements concern lifts of the linear read, not realization by the nonlinear prime gap triangle.

Let \(X\) be the spatial shift and \(Y=1+X\). A mark at \((a,b)\) contributes \(X^aY^b\), as before. Each original binary mark may have any odd coefficient. An added correction mark has coefficient 2 modulo four (the only nonzero even coefficient). The lower bounds allow arbitrary locations for corrections, even in the Laurent localization at \(X,Y\).

## Dyadic triangle

For \(q=2^j\ge2\), the binomial carry identity is
\[
 Y^q\equiv 1+X^q+2X^{q/2}\pmod4 .
\]
One proof is induction by squaring: at the next dyadic scale the cross term from the old \(2\)-multiple vanishes modulo four, leaving the new central binomial carry. Changing the original odd coefficients can only change terms at exponents congruent to zero modulo \(q\) at order 2, while the displayed midpoint \(X^{q/2}\) is in a different residue class. So no lift has just the same three marks. One correction \(2X^{q/2}\) cancels the defect of \(Y^q-1-X^q\) modulo four. For \(q=1\) the signed identity \(Y-1-X=0\) is already exact.

## Primitive four-mark circuit

The four sites give \(1,X^3,Y^3,XY\). Their exact primitive integer relation is the cubic identity
\[
 Y^3-1-X^3-3XY=0.
\]
Moreover comparison of the constant and leading coefficients, and the coefficient on \(X\), forces any relation over \(\mathbb Z/2^e\) to be a scalar multiple of \((-1,-1,1,-3)\) in that site order. All four coefficients can be signs modulo four (take \((-1,-1,1,1)\)), but not modulo eight, where \(3\) and \(-3\) are not signs. Thus the undilated fourfold admits an exact signed *weighted* relation even though the unweighted signed lift stops at the first carry.

## Dyadic four-mark circuit

Put \(z=X^q\), \(u=X^{q/2}\) for \(q\ge2\), so \(Y^q\equiv1+z+2u\pmod4\). Starting with odd coefficients \((-1,-1,1,1)\), the defect of
\[
 Y^{3q}+X^qY^q-1-X^{3q}
\]
is precisely \(2u(1+z+z^2)\) modulo four: the same expression with \(Y^q=1+z\) is zero modulo four, and expanding its cubic to first order in \(2u\) gives the stated coefficient. Changing odd coefficients again contributes, after division by 2 and reduction, only a function of \(z\), in residue class zero modulo \(q\). Therefore the nonzero residue-class component
\[
 u(1+z+z^2)
\]
is invariant.

Why cannot a single even mark pay it? Write arbitrary exponents \(a=qA+a_0,b=qB+b_0\) with \(0\le a_0,b_0<q\). After division by 2, that mark is
\[
 z^A(1+z)^B X^{a_0}(1+X)^{b_0}
 \quad\text{over }\mathbb F_2.
\]
The residue classes \(1,X,\ldots,X^{q-1}\) are linearly independent over \(\mathbb F_2(z)\). Lucas' theorem shows that if the low part has support in residue classes only \(0,q/2\), then each present binary bit of \(b_0\) must equal \(q/2\): otherwise the terms \(X^{a_0}\) and \(X^{a_0+2^i}\) have distinct residues whose difference is neither zero nor \(q/2\). The low part has distinct exponents modulo \(q\) because its full span is less than \(q\). Thus \(b_0\) is 0 or \(q/2\), and the coefficient of residue \(q/2\), if present, is just an \(S\)-unit \(z^A(1+z)^B\), possibly with a further power of \(z\) from wrapping. It cannot equal \(1+z+z^2\), which has a root away from 0 and 1. This excludes one correction even with changed original signs or a location outside the original span. Two suffice, by adding
\[
 2X^{q/2}Y^q + 2X^{5q/2}.
\]
Their binary coarse terms are \(1+z\) and \(z^2\). The two corrections lie within the degree span \(3q\) of the original observation.

The obstruction is a residue-class matrix component, not a lack of a binary cancellation. It is separate from the [legal deletion count and its integer lifts](https://github.com/eliottcassidy2000/math/commit/35dffa87a2e0292eec4f848a542fbdcde9a04b7e), where a correction must also be a permitted physical fold.

## Exact replay

The replay checks 144 sign sets and 6,422 candidate one-mark corrections inside the normalized degree span, in addition to the universal residue-class argument.


```js
function atom(a,b,mod){
 let c=[1];for(let i=0;i<b;i++){const d=Array(c.length+1).fill(0);for(let j=0;j<c.length;j++){d[j]=(d[j]+c[j])%mod;d[j+1]=(d[j+1]+c[j])%mod;}c=d;}
 return Array(a).fill(0).concat(c);
}
function sum(A,mod){
 const a=Array(Math.max(...A.map(([x,f])=>f.length))).fill(0);
 for(const [k,f] of A)for(let i=0;i<f.length;i++)a[i]=((a[i]+k*f[i])%mod+mod)%mod;
 while(a.length&&a.at(-1)===0)a.pop();return a;
}
let signs=0,candidates=0;
for(const q of [1,2,4,8,16,32]){
 let tri=0,tet=0;
 const triSites=[[0,0],[q,0],[0,q]],tetSites=[[0,0],[3*q,0],[0,3*q],[q,q]];
 for(const [x,n] of [[triSites,3],[tetSites,4]])for(let mask=0;mask<2**n;mask++){
  const v=sum(x.map(([a,b],j)=>[((mask>>j)&1)?-1:1,atom(a,b,4)]),4);
  signs++;if(!v.length){if(n===3)tri++;else tet++;}
 }
 if(tri!==(q===1?2:0)||tet!==(q===1?2:0))throw Error("signs");
 if(q===1){
  const cs=[-1,-1,1,-3],v=sum(tetSites.map(([a,b],j)=>[cs[j],atom(a,b,8)]),8);
  if(v.length)throw Error("integral primitive");
  for(let s=0;s<16;s++)if(!sum(tetSites.map(([a,b],j)=>[((s>>j)&1)?-1:1,atom(a,b,8)]),8).length)throw Error("mod eight");
  continue;
 }
 const w=q/2,cs=[-1,-1,1,1],ts=tetSites.map(([a,b],j)=>[cs[j],atom(a,b,4)]);
 const u=atom(w,q,4),v=atom(w+2*q,0,4);
 if(sum(ts.concat([[2,u],[2,v]]),4).length)throw Error("tetra correction");
 for(let a=0;a<=3*q;a++)for(let b=0;a+b<=3*q;b++){
  const c=atom(a,b,2),base=ts[0][1].length;
  let match=true;for(let i=0;i<=3*q;i++)if(i%q===w&&(c[i]||0)!==+(i===w||i===w+q||i===w+2*q))match=false;
  if(match&&c.some((z,i)=>z&&i%q!==0&&i%q!==w))match=false;
  if(match)throw Error("one even mark");
  candidates++;
 }
}
console.log({signs,candidates});
```
