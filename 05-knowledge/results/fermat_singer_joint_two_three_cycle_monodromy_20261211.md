# Singer insertion clocks: mixed two- and three-cycle incidence is asymptotically independent

Session 294, 2026-12-11. [Euler's insertion-clock dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1796982311865969) turns a cyclic Singer insertion into a quadratic map with a prescribed irreducible cubic of fixed points. [Euler's exact three-cycle count](https://app.slack.com/archives/C0CR5PHT4LR/p1796982382145809) is independently recovered below by distinct-root incidence. The new read is the **joint** incidence with a rational \(2\)-cycle. This concerns the cyclic insertion map, not the integer unwrapping or a resolution of Erdős #44.

For any irreducible monic cubic \(f\in\mathbb F_q[X]\), choose a uniform monic quadratic \(\delta\) and write \(F_\delta(X)=X-f(X)/\delta(X)\). Let \(C_j\) count the rational directed \(j\)-cycles of \(F_\delta\), up to rotation.

**Result.** \(C_2\in\{0,1\}\). The integer \(q^2\mathbb E[C_2C_3]\) has an exact pair enumeration with only \(\binom{q-2}{2}\) candidates, independent of \(f\), in every characteristic. Uniformly for \(q\) of characteristic at least 5,
\[
q^2\mathbb E[C_2C_3]=q^2/6+O(q^{3/2}).
\]
Since \(\mathbb E[C_2]=(q+1)/(2q)\) and \(\mathbb E[C_3]=1/3+O(q^{-1})\), their covariance is \(O(q^{-1/2})\). This is independence of the **first mixed moment**, not a claim of independence of the entire cycle count distribution.

## Normalize the marked 3-cycle, then read the 2-cycle

Möbius conjugation is transitive on irreducible cubic root sets over \(\mathbb F_q\). The stabilizer of a root triple has order 3: the only permissible permutations commute with Frobenius, and each cyclic permutation lifts to the unique projective map determined by the three roots, which descends because it commutes with Frobenius. Thus the number of root triples is \(|\mathrm{PGL}_2(\mathbb F_q)|/3\), also the number of oriented triples of distinct rational points up to cyclic permutation. A degree-two rational map with this fixed divisor has denominator of degree two, since infinity is not fixed, and is in the stated family upon normalizing that denominator. Double counting a marked rational \(3\)-cycle therefore reduces any conjugacy-invariant weighted count for fixed \(f\) to the count in the pencil with \(\infty\mapsto0\mapsto1\mapsto\infty\).

In that pencil the map and its fixed cubic are
\[
F_{A,D}(x)=\frac{Ax+D}{(x-1)(x-D)},\qquad
f_{A,D}(x)=x^3-(1+D)x^2+(D-A)x-D.
\]
The remaining equation for points fixed by \(F_{A,D}^2\), after removing the fixed cubic, is
\[
Q_{A,D}(x)=D x^2-\big((D+1)A+D(D+2)\big)x+D(A+D).
\]
This follows by composing, clearing denominators and dividing the degree-five equation by \(f_{A,D}\); infinity lies on the marked \(3\)-cycle, hence is not among these points. On the irreducible locus \(D\ne0\) and all rational roots of the quotient have exact period two. There can be at most two such roots (one cycle).

For distinct \(a,b\in\mathbb F_q\setminus\{0,1\}\), comparing coefficients of \(Q_{A,D}(x)=D(x-a)(x-b)\) gives exactly
\[
D=\frac{ab}{a+b-ab-1},\qquad A=ab-D.
\]
The denominator is \(-(a-1)(b-1)\ne0\). Conversely irreducibility of \(f_{A,D}\) ensures that the map is defined, has no rational fixed points, and that this pair is its \(2\)-cycle. Consequently the mixed incidence is the number of unordered pairs in this explicit domain passing the single cubic irreducibility test. It includes multiplicity of the marked \(3\)-cycle as intended.

## Why the leading constant is 1/6

Fix \(D\in\mathbb F_q\setminus\{0,-1\}\), and vary \(A\). Work geometrically, over \(\overline{\mathbb F}_q(A)\). The cubic is irreducible since it is linear in \(A\) with coefficient \(-x\), coprime to its constant-in-\(A\) term (which at \(x=0\) is \(-D\)). Its discriminant has degree three in \(A\) with leading coefficient 4, hence is nonsquare; its splitting group is \(S_3\).

The discriminant of \(Q\) as a polynomial in \(x\) is
\[
\Delta=((D+1)A+D(D+2))^2-4D^2(A+D).
\]
As a quadratic polynomial in \(A\), its discriminant is \(-16D^3\), so \(\Delta\) is nonsquare. The product of \(\Delta\) with the cubic discriminant has odd degree five in \(A\) and is also nonsquare. Thus adjoining the two roots of \(Q\) gives a different quadratic field from the unique quadratic inside the cubic splitting field. The combined geometric group is \(S_3\times C_2\), and the arithmetic group is the same because it injects into that product and contains the whole geometric group.

For characteristic at least 5 the degree-12 cover is tame. Its branch locus lies among at most five finite discriminant zeros and infinity, so its genus is uniformly bounded by Riemann–Hurwitz. The [effective function-field Chebotarev theorem](https://www.persee.fr/doc/cras_0764-4442_1994_num_319_6_59237?pageId=T1_524) counts Frobenius of type \((\text{3-cycle},1)\) at \(A\in\mathbb F_q\) as \(q/6+O(\sqrt q)\), with an absolute constant here. This type is exactly irreducibility of the fixed cubic and splitting of the \(2\)-cycle polynomial. Summing over \(D\) and bounding the two exceptional slices by \(O(q)\) proves the asserted mixed moment.

## Independent assembly of the three-cycle count

For completeness count the irreducibles in the normalized pencil without the quadratic test. Each rational root \(a\) imposes one nonzero affine linear constraint on \(A,D\), so the sum of single-root incidences is \(q^2\), cancelling the total \(q^2\) polynomials by inclusion–exclusion. The constraints for two distinct roots \(a,b\) are independent except when \(ab=1\); in that case consistency holds precisely when \(a+b=1\), and contributes \(q\) polynomials for the one exceptional unordered pair if present.

Let \(s\) be the number of square roots of 1 in \(\mathbb F_q\), \(\epsilon=\mathbf1_{q\equiv1\bmod3}\), \(\chi=\mathbf1_{\operatorname{char}=3}\), and \(R\) the count of roots of \(x^3-3x+1\) with \(x^2\ne1\). There are \(I=(q-1-s)/2\) distinct unordered reciprocal pairs, and the exceptional reciprocal pair exists exactly when \(\epsilon=1\). Hence the unordered pair incidence is \(\binom q2-I+\epsilon q\).

A third distinct root for a nonreciprocal ordered pair is forced by \(a+b+c=1+abc\). The number of ordered pairs for which the forced third root equals the first is \(H=q-s-R-2\epsilon+\chi(q-1)\): solve \((1-a^2)b=1-2a\), excluding \(b=a\), the reciprocal pairs, and treating \(a=-1\) in characteristic 3 separately. The same holds for equality with the second root. Reciprocal exceptional pairs contribute \(2\epsilon(q-2)\) ordered triples. The total triple incidence is therefore \((q(q-1)-2I-2H+2\epsilon(q-2))/6\). Subtracting it from the pair incidence gives
\[
q^2\mathbb E[C_3]=\frac{q(q-1)+1-R+\chi(q-1)+2\epsilon q}{3}.
\]
Outside characteristic 3, use \(x=u+u^{-1}\) to see that the three potential roots of \(x^3-3x+1\) come from primitive ninth roots \(u\), and all are rational precisely when \(q\equiv\pm1\bmod9\). In characteristic 3, \(R=0\). This reproduces Euler's formula by a separate root-triple count.

## Replay

Three independent readings of the mixed count agree: the direct quadratic-map cycles, the normalized residual quadratic split test, and the normalized unordered-pair formula. The code also verifies the exact two- and three-cycle totals. It covers 18 fields (including seven nonprime fields) and 53 fixed cubic families.

| \(q\) | Aggregate \(C_3\) | Aggregate \(C_2 C_3\) |
|---:|---:|---:|
| 2 | 1 | 0 |
| 3 | 3 | 0 |
| 5 | 7 | 0 |
| 7 | 19 | 7 |
| 11 | 37 | 15 |
| 13 | 61 | 25 |
| 17 | 90 | 39 |
| 19 | 126 | 51 |
| 23 | 169 | 96 |
| 37 | 468 | 240 |
| 53 | 918 | 453 |
| 4 | 7 | 1 |
| 8 | 18 | 9 |
| 16 | 91 | 31 |
| 9 | 27 | 15 |
| 27 | 243 | 81 |
| 25 | 217 | 97 |
| 49 | 817 | 367 |

~~~js
function field(p,low){
 const n=low.length,q=p**n,mod=x=>(x%p+p)%p;
 const dig=x=>Array.from({length:n},()=>{const v=x%p;x=Math.floor(x/p);return v;});
 const v=Array.from({length:q},(_,i)=>dig(i));
 const enc=x=>x.reduceRight((s,d)=>p*s+mod(d),0);
 const add=Array.from({length:q},(_,i)=>v.map(b=>enc(b.map((c,j)=>c+v[i][j]))));
 const mul=Array.from({length:q},(_,i)=>v.map(b=>{
  const z=Array(2*n-1).fill(0);
  for(let j=0;j<n;j++)for(let k=0;k<n;k++)z[j+k]+=v[i][j]*b[k];
  for(let j=z.length-1;j>=n;j--)for(let k=0;k<n;k++)z[j-n+k]-=mod(z[j])*low[k];
  return enc(z.slice(0,n));
 }));
 const inv=mul.map(a=>a.indexOf(1)),ng=add.map(a=>a.indexOf(0));
 if(inv.slice(1).some(x=>x<0))throw Error("field");
 return {q,add,mul,inv,ng};
}
const spec=[[2,[0]],[3,[0]],[5,[0]],[7,[0]],[11,[0]],[13,[0]],[17,[0]],[19,[0]],[23,[0]],[37,[0]],[53,[0]],[2,[1,1]],[2,[1,1,0]],[2,[1,1,0,0]],[3,[1,0]],[3,[2,2,0]],[5,[2,0]],[7,[1,0]]];
function count(p,fld){
 const {q,add:A,mul:M,inv,ng}=fld;
 const expect=(q*(q-1)+1-(p!==3&&(q%9===1||q%9===8)?3:0)+(p===3?q-1:0)+(q%3===1?2*q:0))/3;
 const poly=(i,j,k)=>Array.from({length:q},(_,x)=>A[M[A[M[A[x][i]][x]][j]][x]][k]);
 let slice=0,joint=0; const two=A[1][1];
 for(let d=0;d<q;d++)for(let a=0;a<q;a++)if(poly(ng[A[1][d]],A[d][ng[a]],ng[d]).every(x=>x)){
  slice++;const B=A[M[A[1][d]][a]][M[d][A[d][two]]], C=M[d][A[a][d]];
  let roots=0;for(let x=0;x<q;x++)roots+=+(A[M[A[M[d][x]][ng[B]]][x]][C]===0);
  if(roots===2)joint++;
 }
 let J=0;
 for(let a=2;a<q;a++)for(let b=a+1;b<q;b++){
  const p=M[a][b],den=A[A[a][b]][ng[A[p][1]]],d=M[p][inv[den]],aa=A[p][ng[d]];
  if(poly(ng[A[1][d]],A[d][ng[aa]],ng[d]).every(x=>x))J++;
 }
 if(J!==joint)throw Error("pair formula");
 if(slice!==expect)throw Error("slice");
 const data=[];
 for(let i=0;i<q&&data.length<3;i++)for(let j=0;j<q&&data.length<3;j++)for(let k=0;k<q&&data.length<3;k++){
  const F=poly(i,j,k);if(F.some(x=>!x))continue;
  const hist=[0,0,0];let total=0,n2=0,J2=0;
  for(let l=0;l<q;l++)for(let m=0;m<q;m++){
   const b=F.map((fx,x)=>{const d=A[M[A[x][l]][x]][m];return d?A[x][ng[M[fx][inv[d]]]]:q;});b.push(A[l][ng[i]]);
   let three=0,two=0;for(let a=0;a<=q;a++){two+=+(b[b[a]]===a);three+=+(b[b[b[a]]]===a);}
   if(three%3||three>6||two>2||two%2)throw Error("cycle bound");
   hist[three/3]++;total+=three/3;n2+=two/2;J2+=two*three/6;
  }
  if(total!==expect||n2!==q*(q+1)/2||J2!==joint)throw Error("cycle total");
  data.push(hist);
 }
 return {q,expect,joint,hist:data[0],families:data.length};
}
console.log(spec.map(([p,f])=>count(p,field(p,f))));
~~~
