# One scalar separates the flat two-mark decks at every compact rail length

The [40-site two-direction witness](slack_seminar_compact_common_frequency_40_sites_20261210.md), extended to all \(k\ge4\) by [Euler's ordinary rails](https://app.slack.com/archives/C0CR5PHT4LR/p1796866186408859), has identical named one-deletion weight ledgers. The flat two-deletion decks differ for **every** \(k\), without keeping the grouping or any site names. A single scalar, the sum of squares of the \((k-2)\)-nd binomial weight moment over all unordered two-mark sets, certifies it. Its signed difference alternates with \(k\).

For each pair \(I\) let \(P_{\epsilon,I}(z)\) be the weight polynomial of the words zero at both marked sites in chart \(\epsilon\). Put \(m_{\epsilon,I}=[t^{k-2}]P_{\epsilon,I}(1+t)\), so its summands are \(\binom{\mathrm{wt}}{k-2}\). Write \(q=k-4\), \(\omega=k\bmod2\), and in the following expression set \(z=1+t\). Then
\[
\boxed{\ \sum_I(m_{0,I}^2-m_{1,I}^2)
=(-1)^{q+1}48\,2^q[t^q](1+z)^2
\left[z^{16+\omega}(1+z^2+z^4)(z^3+z^5)^q
    +3(1+\mathbf1_{q=0})z^{20}(2z^4)^q\right].\ }
\]
The coefficient is strictly positive. In particular the first values for \(k=4,5,6,7,8\) are \(-1728,\ 112896,\ -7002624,\ 387793920,\ -17779961856\). No large tags or search over long rails are needed.

## Product readout and moment contraction

Use local addresses \(x=0,\ldots,7\), \(h=1\), and rail representatives giving a \(k\)-circuit in the quotient. Multiplicities of the four special rails and an ordinary rail are
\[
 \begin{array}{c|rrrrrrrr}
 1&5&2&2&1&0&0&0&0\\
 2&4&1&1&2&0&0&0&0\\
 3&0&0&3&2&0&0&4&1\\
 4&4&1&0&0&1&2&0&0\\
 \mathrm{ord}&3&1&1&1&1&1&0&0 .
 \end{array}
\]
The base has one each at \(2,3,4,5\) and, if \(\omega=1\), also one at \(h\). The second chart shears one rail by \(h\), keeping the coordinate labels and multiplicities.

For a character \(\lambda\) on \(K=\mathbb F_2^3\), put \(A_i(\lambda)=\sum_x m_i(x)(-1)^{\lambda(x)}\) and \(w_i(\lambda,\eta)=(N_i-(-1)^\eta A_i(\lambda))/2\), where \(N_i=\sum_x m_i(x)\). The rail bits satisfy \(\sum_i\eta_i=0\) in chart 0 and \(\lambda(h)\) in chart 1 in these effective coordinates. A mark at \(x\) fixes \(\eta_i=\lambda(x)\). For marks on distinct rails \(i,j\), the difference \(P_{0,I}-P_{1,I}\) has one factor \(z^{w_l(\lambda,0)}-z^{w_l(\lambda,1)}\) for each unmarked rail, summed over odd \(\lambda\). Each such factor begins at \(t^1\) with coefficient \(-A_l(\lambda)\). Consequently the first possible difference is
\[
 m_{0,I}-m_{1,I}
 =(-1)^{k-2}\sum_{\lambda(h)=1}(-1)^{\lambda(x+y)}
            \prod_{l\ne i,j} A_l(\lambda).
\]
If the marks occupy fewer than two rails, the difference at this moment is zero: every nonzero parity difference still has at least \(k-1\) unmarked factors.

For the squared comparison multiply this expression by the moment of \(P_{0,I}+P_{1,I}\) and sum over the actual sites, counting multiplicities. In the character \(\mu\) contribution to the sum, unmarked rails give factors
\[
 U_l=z^{w_l(\mu,0)}+z^{w_l(\mu,1)}.
\]
When \(\mu(h)=0\), the two charts have the same parity, so there is a second contribution with \(V_l=z^{w_l(\mu,0)}-z^{w_l(\mu,1)}\); its sign is \((-1)^{\mu(x+y)}\) from the marked rails. In either contribution the base multiplies by \(z^{w_{\rm base}(\mu)}\). Thus each marked-rail sum over \(x\) is
\[
 \sum_x m_i(x)(-1)^{(\lambda+s\mu)(x)}
                      z^{w_i(\mu,\mu(x))}
\]
with \(s=0\) for the plus term, \(s=1\) for the extra even-character term. This reduces the whole comparison to eight possible \(\mu\)'s and four possible odd \(\lambda\)'s.

## The small polynomial reduction

An ordinary unmarked rail has \(A_l(\lambda)=2\) for every odd \(\lambda\). For each choice of marked rails, factor the ordinary unmarked contributions \(2U_{\rm ord}\), or \(2V_{\rm ord}\) in the even-character correction. The residual polynomials come from at most four special rails and two marked ordinary representatives. Group by the number of marked ordinary rails (0, 1, or 2). In the last two groups every sum is zero, pairing odd \(\mu\)'s (which have identical ordinary factors) and separately summing the even ones. For zero ordinary marks, the only nonzero residuals are:
- plus, summed over odd \(\mu\): \(-48 z^{16+\omega}(1-z^2)(1-z^6)\);
- plus, \(\mu=6\): \(-144z^{20}(1-z^2)^2\);
- extra even-character term, \(\mu=6\): the same \(-144z^{20}(1-z^2)^2\).

For odd \(\mu\), \(U_{\rm ord}=z^3+z^5\). For \(\mu=6\), \(U_{\rm ord}=2z^4\) and \(V_{\rm ord}=0\). Thus the last term only survives if \(q=0\). Substitute these into the coefficient of \(t^{k-2}\) in the contraction and use \(1-z^2=-t(1+z)\), \(1-z^6=(1-z^2)(1+z^2+z^4)\); this proves the boxed formula. The summed scalar is independent of the individual marked coordinates, so it separates the *flat* decks.

Here is an exact replay of the residual polynomial reduction. Arrays are ordinary power-series coefficients in \(z\). The code omits the optional base \(h\)-site, which just multiplies the odd terms by \(z^\omega\).

```js
const tables=()=>{
const R=[[5,2,2,1,0,0,0,0],[4,1,1,2,0,0,0,0],[0,0,3,2,0,0,4,1],[4,1,0,0,1,2,0,0],[3,1,1,1,1,1,0,0],[3,1,1,1,1,1,0,0]];
const p=x=>(x^(x>>1)^(x>>2))&1,V=Array.from({length:8},(_,i)=>i);
const L=R.map(x=>x.reduce((a,b)=>a+b));
const A=R.map(X=>V.map(c=>X.reduce((a,m,x)=>a+m*(-1)**p(c&x),0)));
const weights=(i,c)=>[(L[i]-A[i][c])/2,(L[i]+A[i][c])/2];
const add=(a,b,s=1)=>{for(let i=0;i<b.length;i++)if(b[i])a[i]=(a[i]||0)+s*b[i];return a;};
const mul=(a,b)=>{let r=[];for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)if(a[i]&&b[j])r[i+j]=(r[i+j]||0)+a[i]*b[j];return r;};
const mono=(a,b=1)=>{let R=[];R[a]=b;return R;};
const dense=a=>Array.from({length:a.length},(_,i)=>a[i]||0);
let K=[];
for(let m of V){
 let by=[0,1].map(s=>Array.from({length:3},()=>[]));
 let W=R.map((r,i)=>weights(i,m));
 let base=[2,3,4,5].reduce((s,y)=>s+p(y&m),0);
 for(let f of [1,3,5,7])for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
  let c=+(i>=4)+ +(j>=4);
  if(c===1&&j!==4)continue;
  for(let s of [0,1]){
   if(s&&p(m&1))continue;
   const D=i=>R[i].reduce((P,v,x)=>v?add(P,mono(W[i][p(x&m)],v*(-1)**(p(x&f)+s*p(x&m)))):P,[]);
   let z=mul(D(i),D(j));
   for(let a=0;a<4;a++)if(a!==i&&a!==j){
    z=mul(z,add(mono(W[a][0],A[a][f]),mono(W[a][1],A[a][f]*(s?-1:1))));
   }
   z=mul(z,mono(base));
   add(by[s][c],z)
  }
 }
 K.push({m,base,ord:W[4],by:by.map(b=>b.map(dense))});
}
return K;
};
const R=tables();
const terms=a=>a.flatMap((v,i)=>v?[[i,v]]:[]);
const sums=(L,c)=>{let a=[];for(let x of L) x.by[0][c].forEach((v,i)=>a[i]=(a[i]||0)+v);return terms(a);};
const odd=[0,1,2].map(c=>sums(R.filter(x=>x.m%2),c));
const even=R.filter(x=>x.m%2===0).map(x=>x.by.map(y=>y.map(terms)));
const z=[[],[],[]], e=[[[20,-144],[22,288],[24,-144]],[],[]];
const check=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));};
check(odd,[[[16,-48],[18,48],[22,48],[24,-48]],[],[]]);
check(even,[[z,z],[z,z],[z,z],[e,e]]);
```
