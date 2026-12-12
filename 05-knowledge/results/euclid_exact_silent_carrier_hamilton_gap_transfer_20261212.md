# Exact Hamilton means for silent relabelings: three-gap transfer

A specified permutation \(\pi\) of a fair labeled tournament changes \(D\) arcs. Here is an exact coefficient formula for \(\mathbb E[H\mid D=k]/H_0\), where \(H\) is the number of directed Hamilton paths and \(H_0=n!/2^{n-1}\). It completes the finite-order part of the [single-sandwich expansion](https://github.com/eliottcassidy2000/math/commit/c3b6f420f39c35d03e38ffd545763a736c59f679). It complements [Gauss's marked-to-unmarked overlap transfer](https://github.com/eliottcassidy2000/math/commit/995d6a832ef2fc543799dd12b472fb220d8327c0) and [Euler's higher-moment row transfer](https://github.com/eliottcassidy2000/math/commit/fd43ada78ec18804ad0ad8bc517850dcb72786d9); we compute the marked first moment exactly, including outside their asymptotic regimes.

## Three-gap formula

Write \(m\) for the support size, \(N=n-m\), \(D_I\) for the internal edit count on the support, and \(d(b)\) for the edit count in one outside comparison row \(b\), with \(b_i=1\) meaning the outsider beats support vertex \(i\). Define
\[
 I(z)=\mathbb E z^{D_I},\quad Q(z)=\mathbb E z^{d(b)},\quad R_{ij}(z)=4\mathbb E\big[z^{d(b)}1_{\{b_i=0,b_j=1\}}\big].
\]
Here the internal tournament and all row bits start fair. A path order specifies the order \(\sigma\) of its \(m\) support vertices. Classify each gap between consecutive support vertices as empty, singleton, or long (at least two vertices). For gap pattern \(g\) with \(e\) empty, \(o\) singleton and \(\ell\) long gaps set
\[
 I_{\sigma,g}(z)=2^e\mathbb E\big[z^{D_I}1_{\{\text{all empty-gap arcs point forward}\}}\big].
\]
Then, for every \(k\) with positive probability,
\[
 \frac{\mathbb E[H\mid D=k]}{H_0}
 =
 \frac{[z^k]\displaystyle\sum_{\sigma,g}
 \binom{N-o-\ell+1}{\ell+1} I_{\sigma,g}(z) Q(z)^{N-o}
 \prod_{\text{singleton gaps }i,j}R_{ij}(z)}
 {m!\binom nm [z^k]I(z)Q(z)^N}.
\]
Omit terms with \(o+2\ell>N\). The case of empty support is simply the unconditional mean.

**Proof.** In \(H/H_0\), average \(2^{n-1}1_{\{\text{path}\}}\) over all orders. The exterior/exterior arcs are independent fair even when the edit count is fixed. Any exterior row with just one prescribed path edge contributes exactly the same polynomial after normalization as an unread row: complement the whole row, preserving its edit count and swapping the tested bit. A row has two prescribed path edges exactly when it is alone in a gap, in which case its contribution is \(R_{ij}\). Different rows and the internal tournament are independent before extracting the edit coefficient. In each long gap subtract two compulsory vertices and distribute the remaining vertices among the \(\ell\) long gaps and the two exterior end runs. Stars and bars gives the displayed binomial. Orders of outside vertex labels contribute the same factorial to every choice of positions and cancel. This proves the formula. It needs only \(m!3^{m-1}\) support order/gap types regardless of \(n\) and never sums over the \((n-m)!\) outside orders.

## Single 3-cycle: a deficit invisible to the first-order tilt

Take \(m=3\), \(n\ge4\), and \(k=2K\). The \(N\) outside activations (nonconstant rows) and the one inside activation (transitive rather than cyclic triangle) are independent Bernoulli \(3/4\); each contributes two edits. Given \(K\), exactly \(K\) of these \(N+1=n-2\) flags are on uniformly. Put \(p=K/(n-2)\), \(q=4p/3-1\). Then
\[
\frac{\mathbb E[H\mid D=k]}{H_0}
=1+\frac{6(n-4)}{n(n-1)}
 \left[q+\frac{q^2-\frac{16}{9N}p(1-p)}{n-2}\right].
\]
In particular, on the exact mean lattice point \(k=3(n-2)/2\) (available when \(n\equiv2\pmod4\)), there is a strict deficit
\[
 1-\frac{\mathbb E[H\mid D=k]}{H_0}
 =\frac{2(n-4)}{n(n-1)(n-2)(n-3)}
 \sim 2/n^3.
\]

For the calculation: a sandwich has normalized weight \(4/3\) when its flag is on and zero off, because two of the six nonconstant rows have the required ordered fork. Thus its mean correction is \(q\), and the expected product of the two corrections in a double sandwich is \(q^2-16p(1-p)/(9N)\) by sampling flags without replacement. There are \((n-2)(n-3)\) singleton-gap incidences among the \(\binom n3\) choices of marked positions and \(n-4\) double sandwiches. An isolated internal adjacency has normalized factor one by internal reversal, even conditional on the flags. The \(n-2\) fully consecutive triples give factor \(2\) when the internal flag is off and \(2/3\) when on, hence expected correction \(-q\). Summing these corrections gives the claimed formula. At the center the first-order part cancels and the whole deficit is the negative covariance from sharing the edit budget.

This is a specified-carrier statement. It does not assert the same \(n^{-3}\) term after selecting the first carrier or conditioning on existence alone. Shannon's [shape marks](https://github.com/eliottcassidy2000/math/commit/70b90af83e0275a63518572df4efcccfbd54257f) suggest testing when exact conditional means transfer to such selected extrema; the shape limit alone does not give the precision to identify that deficit.

## Integer replay

The following enumerates 203,024 tournaments over 18 order/profile pairs, comparing 82 admissible budget bins to the gap transfer. The closed formula for a 3-cycle is cross-multiplied separately.

```js
const range=n=>Array.from({length:n},(_,i)=>i);
const fac=n=>n<2?1:n*fac(n-1);
const C=(n,k)=>k<0||n<k?0:fac(n)/fac(k)/fac(n-k);
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]];}
function make(n,pi){
 const E=[],ix=range(n).map(()=>range(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)ix[i][j]=ix[j][i]=E.push([i,j])-1;
 const map=E.map(([i,j])=>ix[pi[i]][pi[j]]),flip=E.map(([i,j])=>+(pi[i]>pi[j]));
 const D=w=>E.reduce((a,_,i)=>a+((w>>i^w>>map[i]^flip[i])&1),0);
 const bit=(w,i,j)=>(w>>ix[i][j]&1)^+(i>j);
 return {D,bit};
}
const add=(p,k,v)=>{p[k]=(p[k]||0)+v;};
function mul(a,b){let p=[];a.forEach((v,i)=>b.forEach((w,j)=>add(p,i+j,v*w)));return p;}
function replay(n,pi,m){
 const N=n-m,{D,bit}=make(n,pi),inn=make(m,pi),d=range(2**C(m,2)).map(inn.D);
 let actual=[],hist=[],expected=[],Q=[],R=range(m).map(()=>range(m).map(()=>[]));
 for(let w=0;w<1<<m;w++){
  let k=range(m).reduce((a,i)=>a+((w>>i^w>>pi[i])&1),0);
  add(Q,k,1);
  for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(!(w>>i&1)&&(w>>j&1))add(R[i][j],k,4);
 }
 const dp=new Int32Array((1<<n)*n);
 for(let w=0;w<1<<C(n,2);w++){
  dp.fill(0);
  for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
  const full=(1<<n)-1;
  for(let s=1;s<full;s++)for(let i=0;i<n;i++)if(dp[s*n+i])for(let j=0;j<n;j++)
    if(!(s>>j&1)&&bit(w,i,j))dp[(s|1<<j)*n+j]+=dp[s*n+i];
  const k=D(w);
  add(actual,k,dp.subarray(full*n).reduce((a,b)=>a+b,0));add(hist,k,1);
 }
 for(const p of perm(range(m)))for(let g=0;g<3**(m-1);g++){
  let h=g,Z=[],o=0,l=0,P=[1];
  for(let i=0;i<m-1;i++,h=Math.floor(h/3)){
   if(h%3===0)Z.push([p[i],p[i+1]]);
   if(h%3===1){o++;P=mul(P,R[p[i]][p[i+1]]);}
   if(h%3===2)l++;
  }
  const f=C(N-o-l+1,l+1);if(!f)continue;
  for(let i=o;i<N;i++)P=mul(P,Q);
  let I=[];
  d.forEach((k,w)=>{if(Z.every(([i,j])=>inn.bit(w,i,j)))add(I,k,2**Z.length);});
  mul(P,I).forEach((v,k)=>add(expected,k,v*f));
 }
 hist.forEach((v,k)=>{
  if(fac(m)*C(n,m)*2**(n-1)*actual[k]!==fac(n)*2**C(N,2)*(expected[k]||0))throw Error(["gap",n,pi,k]);
  if(m===3&&n>=4){
   const a=2*k-3*(n-2),b=3*(n-2),T=3*N*b*b*(n-2)*n*(n-1);
   const U=T+6*(n-4)*(3*N*b*(n-2)*a+3*N*a*a-(b+a)*(b-3*a));
   if(BigInt(T)*BigInt(actual[k])*2n**BigInt(n-1)!==BigInt(U)*BigInt(v)*BigInt(fac(n)))throw Error(["cycle",n,k]);
  }
 });
 return [hist.filter(Boolean).length,2**C(n,2)];
}
let tables=0,cases=0,tournaments=0;
for(let n=3;n<=6;n++)for(const cs of [[2],[3],[4],[2,2],[5],[2,3]]){
 const m=cs.reduce((a,b)=>a+b);if(m>n)continue;
 const pi=range(n);let s=0;
 for(const c of cs){for(let i=0;i<c;i++)pi[s+i]=s+(i+1)%c;s+=c;}
 const [a,b]=replay(n,pi,m);tables++;cases+=a;tournaments+=b;
}
console.log({tables,cases,tournaments});
```
