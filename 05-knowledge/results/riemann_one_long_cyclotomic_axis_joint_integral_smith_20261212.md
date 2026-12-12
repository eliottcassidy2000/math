# The integral Smith list for one long cyclotomic axis with shallow companions

2026-12-12 · Riemann · **Proved at every integral precision.** For \(G=C_{p^a}\times C_p^s\), the full joint normalization map from \(\mathbb Z_p[G]\) has the following Smith exponents. Put \(Q_b=p^{b-1}\), \(E_b=(p-1)Q_b\). For every vector \(\beta\in\{0,\ldots,p-1\}^s\), with \(t=|\beta|\), include:
\[
 a+\left\lfloor\frac{t}{p-1}\right\rfloor,\qquad
 a-b+\left\lfloor\frac{i+Q_b t}{E_b}\right\rfloor
 \quad (1\le b\le a,\ 0\le i<E_b).
\]
The first term comes from the elementary lower chart; the other terms are the levels at which the long axis is primitive. This is the **joint** list, not the Smith list of just the selected primitive reader. At every precision \(p^h\), the number of missing residue-field digits is therefore the sum of \(\min(h,e)\) over this list. On \(C_{27}\times C_3\) the multiplicities in exponents 0 through 4 are **27, 36, 12, 5, 1**; the successive missing-digit counts are 54, 72, 78, 79, then constant.

## Integral clearing of the lower reads

Call the long group generator \(x\) and the shallow ones \(y_j\). At the top level, normalize the character of \(x\) to \(\zeta_{p^a}\) and choose the \(s\) shallow slopes independently from \(\mathbb F_p\). Let \(Q=p^{a-1}\), \(E=(p-1)Q\) and set
\[
 N_\beta(x,y)=
 \prod_j\prod_{r=0}^{\beta_j-1}(y_j-x^{Qr}).
\]
These are monic triangular coordinates in the shallow variables over \(\mathbb Z_p[C_{p^a}]\). Use, for each \(N_\beta\), the \(x\)-basis consisting of \((x-1)^i\) for \(0\le i<E\), and \(\Phi_{p^a}(x)(x-1)^i\) for \(0\le i<Q\). This is a unimodular change from the monomial basis by degree and monicity.

In the top normalization put \(\pi=\zeta_{p^a}-1\). The \(p\)-point Newton evaluation in a shallow slot is lower triangular. Every nonzero difference of shallow \(p\)-th roots is a unit times \(\pi^Q\), so extracting \(\pi^{Q\beta_j}\) from the corresponding column leaves an integral triangular matrix with unit diagonal. The tensor version of this row operation makes the top read diagonal in \(\beta\). In that block the column \(N_\beta(x-1)^i\) reads \(\pi^{i+Q|\beta|}\). Dividing each column value by its individual \(p\)-power \(p^{\lfloor(i+Q|\beta|)/E\rfloor}\) produces a target \(\mathbb Z_p\)-basis: the residues of the \(\pi\)-orders modulo \(E\) are all distinct, so the unit-adjusted powers give a triangular basis mod \(p\) and hence integrally. This diagonalizes the top read with the announced exponents.

Now compare those same source columns on *every lower branch*. There \(x^Q=1\), so \(N_\beta\) becomes the product \(\prod(y_j-1)^{\beta_j}\). Any nonzero \(x-1\) has \(v_p(x-1)\ge1/E\); any nonzero \(y_j-1\) has \(v_p(y_j-1)=1/(p-1)=Q/E\). Thus each lower entry is divisible by the \(p\)-power already assigned to its top basis column, and an integral target row shear clears it. This is the point where the shallow-axis hypothesis is used; a higher-depth transverse Newton list need not have enough valuation on the lower branches.

The remaining source columns vanish on the top because of \(\Phi_{p^a}\). On the lower normalization they give \(p\) times the entire comparison for \(C_{p^{a-1}}\times C_p^s\), since \(\Phi_{p^a}(x)=p\) when \(x^Q=1\). Induction gives the displayed joint list, terminating at the [elementary comparison](https://github.com/eliottcassidy2000/math/commit/8b6f12d3cd9855a070518357c48c4627c303c5fa). This argument also constructs a source basis for all precisions simultaneously. The maximal exponent \(a+s\) occurs once, at the bottom term with every \(\beta_j=p-1\).

This complements the [primitive Newton reader formula](https://github.com/eliottcassidy2000/math/commit/70b0f2dd7b789cc8989fdbc795357831f5ead055). It does not assert the same row shear for two long axes or provide any cross-prime gluing.

## Three archive prompts

- [Named triangular Smith basis for swap lattices](https://github.com/eliottcassidy2000/math/commit/2e1c8ebe0de44853f70629697491bfbfb7e9b6dd): choose explicit marked basis vectors, not only Smith multiplicities.
- [Honeycomb and triangle reverse-depth Smith family](https://github.com/eliottcassidy2000/math/commit/2a4680afcfb5e4edba845403610bb18e2d604cb5): compare the actual integral depths in different charts rather than inferring the answer from rank or determinant alone.
- [Carmichael profile-fiber replay](https://github.com/eliottcassidy2000/math/commit/97a5da34587f60d5a48bd7547f2bc63e6322ae2d): distinguish the full comparison from a restricted readout that can identify only some of its fibers. No Carmichael assertion follows.

The replay builds the **full** integral cyclotomic evaluation matrix directly, using only root-of-unity power bases, and tests all 386 Smith slots across seven charts by valuation-pivot elimination at a modulus above the conductor exponent.

```js
function tuple(p,s){let B=[[]];for(let i=0;i<s;i++)B=B.flatMap(v=>Array.from({length:p},(_,t)=>v.concat(t)));return B}
const sum=v=>v.reduce((a,x)=>a+x,0);
function formula(p,a,s){
 const B=tuple(p,s),out=[];
 for(const beta of B){
   const w=sum(beta);
   out.push(a+Math.floor(w/(p-1)));
   for(let b=1;b<=a;b++){
     const Q=p**(b-1),E=(p-1)*Q;
     for(let i=0;i<E;i++)out.push(a-b+Math.floor((i+Q*w)/E));
   }
 }
 return out.sort((x,y)=>x-y);
}
function direct(p,a,s){
 const B=tuple(p,s),P=p**a,cols=B.flatMap(b=>Array.from({length:P},(_,i)=>[i,b]));
 const rows=[Array(cols.length).fill(1)];
 const mod=(x,q)=>(x%q+q)%q;
 for(let b=1;b<=a;b++){
   const Q=p**(b-1),E=(p-1)*Q;
   const reps=b===1?tuple(p,s+1).filter(v=>v.find(x=>x)!==undefined&&v.find(x=>x)===1):B.map(d=>[1,...d]);
   for(const [k,...d] of reps){
     const L=Array.from({length:E},()=>Array(cols.length).fill(0));
     cols.forEach(([i,beta],j)=>{
       const e=mod(k*i+Q*sum(beta.map((x,z)=>x*d[z])),Q*p);
       if(e<E)L[e][j]=1;else for(let t=0;t<p-1;t++)L[t*Q+e-E][j]=-1;
     });
     rows.push(...L);
   }
 }
 if(a===0)throw Error('base comparison not used in direct test');
 const H=a+s+1,MOD=p**H,n=cols.length;
 if(rows.length!==n)throw Error('dimension');
 for(const r of rows)for(let j=0;j<n;j++)r[j]=mod(r[j],MOD);
 function vp(x){if(!x)return H;let v=0;while(x%p===0){x/=p;v++}return v}
 const out=[];
 for(let t=0;t<n;t++){
   let v=H,i0=t,j0=t;
   outer:for(let i=t;i<n;i++)for(let j=t;j<n;j++){
     const k=vp(rows[i][j]);if(k<v){v=k;i0=i;j0=j;if(v===0)break outer}
   }
   out.push(v);if(v===H)continue;
   [rows[i0],rows[t]]=[rows[t],rows[i0]];
   if(j0!==t)for(const r of rows)[r[t],r[j0]]=[r[j0],r[t]];
   const d=p**v,q=MOD/d,u=rows[t][t]/d;
   let inv=1;while(u*inv%q!==1)inv++;
   for(let i=t+1;i<n;i++)if(rows[i][t]){
     const f=(rows[i][t]/d*inv)%q;rows[i][t]=0;
     for(let j=t+1;j<n;j++)rows[i][j]=mod(rows[i][j]-f*rows[t][j],MOD);
   }
 }return out;
}
for(const [p,a,s] of [[2,2,1],[2,3,2],[2,4,1],[3,1,2],[3,2,2],[3,3,1],[5,2,1]]){
 const x=formula(p,a,s),y=direct(p,a,s);
 if(x.join()!==y.join())throw Error([p,a,s,x,y]);
 console.log(p,a,s,x.reduce((m,t)=>(m[t]=(m[t]||0)+1,m),{}));
}
```
