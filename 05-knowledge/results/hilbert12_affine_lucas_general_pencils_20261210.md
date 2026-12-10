# Lucas blocks read the Smith torsion of affine direction sets

For \(q=p^k\), take \(t\) distinct projective directions in the affine field plane \(\mathbb F_q^2\), with incidence matrix \(M\) whose rows are the lines in those directions and columns the cells. This extends [the four-direction cross-ratio calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796922554900099) in a different direction: an exact mod-\(p\) formula for **arbitrary** slopes, with a closed integer Smith formula when the slopes come from the prime field and \(t\le p+1\). The classical all-direction case is part of [Chandler–Sin–Xiang](https://arxiv.org/abs/math/0312506); no novelty is claimed for it.

## A rank test on each homogeneous degree

Write a direction as \(x+s y\) for finite \(s\), or \(y\) for infinity. Extend scalars from \(\mathbb F_p\) to \(\mathbb F_q\), preserving rank. The indicators of one direction span all functions of its linear form, so replace them by powers of that form of degree \(0,\ldots,q-1\). Polynomial evaluation is injective for polynomials of degree less than \(q\) in each variable. Thus the spans split by total degree \(d\). Define \(J_d\) to be the set of integers \(j\) whose base-\(p\) digits are each at most those of \(d\); these are exactly the surviving binomial terms, by expanding \((1+z)^{d}\) digit by digit in characteristic \(p\). Removing their nonzero column coefficients gives
\[
 \operatorname{rank}_{\mathbb F_p}M
 =\sum_{d=0}^{q-1}\operatorname{rank}_{\mathbb F_q}
 \bigl[(s^j)_{j\in J_d}\ (s\text{ finite});\ (\mathbf1_{j=d})_{j\in J_d}\ (\infty\text{ if used})\bigr].
\]
Here finite \(0^0=1\). In particular this does not assume a generalized Vandermonde submatrix is nonsingular.

For **all** \(r+1\) directions from an embedded \(\mathbb F_r\), \(r=p^e\), let \(\rho(0)=0\) and \(\rho(j)=1+((j-1)\bmod(r-1))\) for \(j>0\). The rank in degree \(d\) is
\[
 |\rho(J_d)|+\mathbf1_{\exists j\in J_d,\ j\ne d,\ \rho(j)=\rho(d)}.
\]
Indeed the finite evaluations of the \(r\) basis functions \(1,s,\ldots,s^{r-1}\) are independent, and duplicate residue columns coincide. The infinity row adds rank precisely when it distinguishes duplicate columns. For instance the five \( \mathbb P^1(\mathbb F_4)\) directions inside the \(\mathbb F_{16}\) plane have binary rank 56; the full plane has rank 81.

## Prime-field slopes: a closed rank and exact torsion

For \(t\) distinct directions defined over \(\mathbb F_p\), let \(w\) be the base-\(p\) digit sum of \(d\). The degree-\(d\) rank is \(\min(t,w+1)\). If \(w\le p-1\), all digit sums from zero to \(w\) occur among \(J_d\), and evaluating on \(\mathbb F_p\) groups exponents by those sums. Infinity sees the unique maximal-weight column if present. The result is ordinary projective Vandermonde of degree \(w\). If \(w\ge p\) all finite evaluations can be separated; if infinity is used, a positive digit sum \(w-(p-1)\) has the same exponent class as \(d\), so it separates from the span of the finite rows. Summing the rank deficits for \(w\le t-2\) by stars and bars gives, for \(t\ge2\),
\[
 \operatorname{rank}_{\mathbb F_p}M=tq-\binom{k+t-1}{t-2}.
\]
The rational rank is \(1+t(q-1)\), by splitting each direction into the constant term and its zero-mean line contrasts; contrasts in distinct directions are orthogonal.

There is also a uniform exponent bound for arbitrary slopes. In the dual of the integer row-group cokernel, a character is a tuple of line functions \(f_s:\mathbb F_q\to\mathbb Q/\mathbb Z\) with \(\sum_s f_s(L_s)=0\). The constants give the \(t-1\) free dual factors; normalize every \(f_s(0)=0\). Apply \(t-1\) differences, one in the kernel of every other direction. They isolate any \(f_s\), and each such increment can be chosen to produce an arbitrary shift along \(L_s\). Thus its additive degree is at most \(t-2\). For \(D=\Delta_h\), the order-\(p\) translation gives
\[
 pD\,U(D)=-D^p,\qquad
 U(D)=1+\sum_{j=2}^{p-1}\frac{\binom pj}{p}D^{j-1}.
\]
The factor \(U(D)\) is invertible on the finite difference span by nilpotence. Iterating shows \(p^aD=(-1)^aD^{1+a(p-1)}U(D)^{-a}\). Summing the original relation along two parallel lines and subtracting also gives \(q(f_s(b)-f_s(b'))=0\). Hence the torsion exponent divides \(p^{\min(k,\lceil(t-2)/(p-1)\rceil)}\) for \(t\ge2\). For \(t\le p+1\) the torsion is elementary, so for prime-field slopes the exact row-group cokernel is
\[
 \mathbb Z^{t-1}\ \oplus\
 (\mathbb Z/p)^{\binom{k+t-1}{t-2}-(t-1)}.
\]
For \(t=1\) it is zero. At \(t=4,p\ge3\) this recovers the prime-field cross-ratio case; at \(t=5,p\ge5\) the torsion multiplicity is \(\binom{k+4}{3}-4\). The general exponent bound is not claimed sharp (the five-view characteristic-two improvement is one example).

## Exact replay

The replay compares each reduced block sum with elimination on the full incidence rows, in characteristics two, three and five, then tests the prime-field formula and the embedded full-subfield pencil.

```js
function test(p,k,f){
 const q=p**k,Q=Array.from({length:q},(_,i)=>i);
 const D=Q.map(x=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p));
 const pack=a=>a.reduceRight((r,x)=>r*p+(x%p+p)%p,0);
 const A=Q.map(a=>Q.map(b=>pack(D[a].map((x,i)=>x+D[b][i]))));
 const N=Q.map(x=>pack(D[x].map(v=>-v)));
 const T=Q.map(a=>Q.map(b=>{
  const w=Array(2*k-1).fill(0);
  for(let i=0;i<k;i++)for(let j=0;j<k;j++)w[i+j]+=D[a][i]*D[b][j];
  for(let i=w.length-1;i>=k;i--)for(let j=0;j<k;j++)w[i-k+j]-=(w[i]%p)*f[j];
  return pack(w.slice(0,k));
 }));
 const P=Q.map(a=>{const J=[1];for(let i=1;i<q;i++)J.push(T[J.at(-1)][a]);return J;});
 function rank(M){
  let r=0;
  for(let j=0;j<M[0].length;j++){
   let i=r;while(i<M.length&&!M[i][j])i++;if(i===M.length)continue;
   [M[r],M[i]]=[M[i],M[r]];const u=M[r],w=T[P[u[j]][q-2]];
   for(let z=j;z<u.length;z++)u[z]=w[u[z]];
   for(i=r+1;i<M.length;i++){const v=M[i];if(v[j]){
     const y=T[N[v[j]]];for(let z=j;z<u.length;z++)v[z]=A[v[z]][y[u[z]]];}}
   r++;
  }return r;
 }
 const choose=(n,k)=>{if(k<0)return 0;let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x;};
 function compare(S,r){
  const full=rank(S.flatMap(s=>Q.map(c=>Q.flatMap(x=>Q.map(y=>+(c===(s<0?y:A[x][T[s][y]])))))));
  let tot=0,pred=0;
  for(let m=0;m<q;m++){
   const J=Q.filter(j=>D[j].every((x,i)=>x<=D[m][i]));
   tot+=rank(S.map(s=>J.map(j=>s<0?+(j===m):P[s][j])));
   if(r){
    const key=j=>j===0?0:1+(j-1)%(r-1);
    pred+=new Set(J.map(key)).size+Number(J.some(j=>j!==m&&key(j)===key(m)));
   }
  }
  if(full!==tot||r&&pred!==tot)throw Error([p,k,full,tot,pred]);
  return tot;
 }
 for(let t=1;t<=p+1;t++)if(compare([-1,...Q.slice(0,t-1)])!==t*q-choose(k+t-1,t-2))throw Error([p,k,t]);
 const full=compare([-1,...Q],q);
 if(full!==(p*(p+1)/2)**k)throw Error("full rank");
 let subfield=null;
 if(p===2&&k===4)subfield=compare([-1,...Q.filter(a=>P[a][4]===a)],4);
 return [p,k,full,subfield];
}
const out=[test(2,2,[1,1]),test(2,3,[1,1,0]),test(3,2,[1,0]),test(2,4,[1,1,0,0]),test(5,2,[2,0])];
if(JSON.stringify(out)!=="[[2,2,9,null],[2,3,27,null],[3,2,36,null],[2,4,81,56],[5,2,225,null]]")throw Error(JSON.stringify(out));
```
