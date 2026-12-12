# A fixed outer Pollock polynomial still admits 630 all-digit ten-mark sets

**Dec 12, 2026.** In the fixed reflected depth-13 evaluation model, keep the outer monic polynomial itself fixed at the normalized \(P_2\) level polynomial. Ramanujan's [outer-read first-lift census](https://github.com/eliottcassidy2000/math/commit/1c2f6d93d9fe1517247521fd9867667de0b2ed0e) leaves 648 ten-mark sets over the full splitting field at the first digit, and his all-digit attainment previously allows the outer monic polynomial to vary. Here **all 648 lift modulo 27** with that polynomial fixed, and **630 of them lift to all digits** by a rescaled Hensel test. The remaining 18 pass modulo 27 and are not classified beyond that. The fixed-model maximum is therefore ten at all digits, but this does not implement the shared physical degree-27 coefficient constraints or prove Pollock.

Work in the unramified degree-six integer ring with generator \(z^6+2z^4+z^2+1=0\). Take \(X_0=1+2Z^2+Z^4+2Z^6\), \(Y_0=1+Z^2+Z^4+Z^6\), \(U_0=2+Z+Z^2-2Z^3+2Z^4+Z^6\), and fixed raw polynomials \(P_j(T)=2j+32259T+25T^2-40T^3\); multiplying by a fixed unit gives the monic version. The three required evaluations at a lifted mark are \(P_2(X)=P_4(Y)=P_2(2-U)=0\). Corrections to \(X,Y\) are capped at degree seven and corrections to \(U\) at degree five, leaving its marked sixth coefficient fixed. The other reflected sign follows by \(Z\mapsto-Z\); adding a centered shift to \(U\) and to the argument \(2-U\)'s reference cancels identically.

## The rank-one deficit at the first digit

For a ten-set, the two chart equations force the degree-\(\le9\) interpolant \(W\) of \(W_*\) from [the two-read computation](https://github.com/eliottcassidy2000/math/commit/1da110294097e04c5664db579b0e48812871ff24). Solve
\[
 (1+2Z^2)G+(1+Z^2)J=W
\]
by polynomial division for a particular pair \(G_0,J_0\). Its freedom is \(G=G_0+(1+Z^2)S,\ J=J_0-(1+2Z^2)S\) for \(\deg S\le5\). At a mark the address derivative \(X'_0=Z(1+Z^2)\) is a unit. Eliminating the address in the outer equation and multiplying by \(Z\) leaves the corrections \(ZK-U'_0S\), exactly all polynomials of degree at most eight: \(ZK\) gives degrees 1–6, and \(S=1,Z^4,Z^5\) supplies the constant and two highest degrees. Thus the final outer obstruction is the top Lagrange coefficient. This also reproduces the 648 fixed-outer ten-sets and excludes all 24 eleven-sets, even with the outer constant column \(Z/P_2'(2-U_0)\) allowed. That first-lift result is concurrent with and credited to Ramanujan.

The literal full system \(F\) has 30 marked equations and 32 variables on a ten-set: 22 coefficients and ten individual addresses. Its residue Jacobian has rank 29, with a one-dimensional left annihilator \(\ell\) and a three-dimensional right kernel. The code obtains both over the residue field, adding the residual column on the right so the pivots also give a particular first-digit solution \(v_0\).

## The next obstruction is affine, and Hensel applies after rescaling

Let \(w_0\) be the literal base coefficients and digit representatives, and choose integral lifts \(K_1,K_2,K_3\) of a right-kernel basis. Use a lifted row \(\ell\) whose residue annihilates the Jacobian. The last test modulo 27 is
\[
 \Phi(\lambda)=\frac{\ell F(w_0+3(v_0+\textstyle\sum_i\lambda_i K_i))}{9}\pmod3.
\]
This is a polynomial of degree at most two in the residue parameters. Taylor expansion of the integral polynomial equations at \(w_0+3v_0\) proves the degree bound: the constant has the tested divisibility, the linear numerator term is divisible by nine because \(\ell\) is a residue left annihilator, and higher terms of order at least three vanish mod 27. In particular integral lifts of the parameters can be multiplied in the ring before evaluation, avoiding hidden carry assumptions.

The replay recovers all coefficients of \(\Phi\) from its values at zero, at the two nonzero base-field scalars on each axis, and at each sum of two axis vectors. All its quadratic coefficients are zero in all 648 cases. In 630 cases its linear part is nonzero, and a single scalar inverse solves it; in 18 the entire obstruction is zero. The replay also substitutes one resulting solution for each set in the literal mod-27 residual.

For the 630 nonconstant cases, choose 29 independent output rows \(P\) of the first residue Jacobian and 29 complementary variable directions \(C\) to the kernel. In the coordinates
\[
 w=w_0+3(v_0+Cu+K\lambda)
\]
consider the **integral polynomial system** \((PF(w)/3,\ \ell F(w)/9)\). Divisibility of its second block is coefficientwise, by the same Taylor expansion including the \(Cu\) directions; the first block is integral since all base residuals are divisible by three. At \(u=0\) and the solved \(\lambda\bmod3\), both blocks vanish mod three. The first block has full derivative in \(u\) and zero derivative in \(\lambda\). The last row has a unit derivative in one \(\lambda\)-direction, as verified by its affine coefficient. Fix the other two parameters and apply ordinary multivariable Hensel to this rescaled system. The row transform \((P,\ell)\) is invertible over the local ring, so the resulting exact solution solves all original equations, with the stated caps and the unchanged outer polynomial. No argument of this kind is asserted for the 18 flat cases.

## Exact replay

First regenerate the 648 eligible ten-sets by the two-read syndrome and last interpolation coefficient; then compute each of the 648 rank-29 systems and the next scalar polynomial. All checks take place in finite rings. The all-digit conclusion uses Hensel as above, not extrapolation from a finite precision.

```js
const fixed=(()=>{
const Q=729,H=[1,0,1,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,1];
const idx=Array.from({length:Q},(_,x)=>Array.from({length:6},()=>{const a=x%3;x=(x-a)/3;return a;}));
const mod=(x,p)=>(x%p+p)%p,enc=a=>a.reduceRight((s,x)=>3*s+mod(x,3),0);
function mul(a,b,p){const C=Array(11).fill(0);
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)C[i+j]+=a[i]*b[j];
 for(let i=10;i>=6;i--){C[i-6]-=C[i];C[i-4]-=C[i];C[i-2]-=2*C[i];}
 return C.slice(0,6).map(x=>mod(x,p));
}
function ev(P,x,p){let a=[0,0,0,0,0,0];for(let j=P.length-1;j>=0;j--){a=mul(a,x,p);a[0]=mod(a[0]+P[j],p);}return a;}
const ad=new Uint16Array(Q*Q),mt=new Uint16Array(Q*Q),neg=idx.map(x=>enc(x.map(x=>-x))),inv=new Uint16Array(Q);
for(let a=0;a<Q;a++)for(let b=0;b<Q;b++){
 ad[a*Q+b]=enc(idx[a].map((v,i)=>v+idx[b][i]));const v=enc(mul(idx[a],idx[b],3));mt[a*Q+b]=v;if(v===1)inv[a]=b;
}
const A=(a,b)=>ad[a*Q+b],M=(a,b)=>mt[a*Q+b],N=(a,b)=>A(a,neg[b]);
const check=x=>{if(!x)throw Error("failed");};
check(inv.slice(1).every(Boolean));
const roots=idx.map((_,i)=>i).filter(i=>!enc(ev(H,idx[i],3)));check(roots.length===18);
const cases=[];
function walk(i,yes,sym){
 if(yes.length===7){if(sym[4]===A(sym[2],1))cases.push(roots.filter(r=>!yes.includes(r)));return;}
 for(let j=i;j<=roots.length-(7-yes.length);j++){
  const t=roots[j],z=sym.map((b,k)=>k?A(b,M(t,sym[k-1])):b);walk(j+1,[...yes,t],z);
 }
}
walk(0,[],[1,0,0,0,0]);check(cases.length===24);
const X=[1,0,2,0,1,0,2],Y=[1,0,1,0,1,0,1],P=j=>[2*j,32259,25,-40],der=x=>x.slice(1).map((a,i)=>a*(i+1));
function getrows(shift,sign,cap,flex){
 const U=[2+shift,-sign,1,2*sign,2,0,1],P2=P(2),P4=P(4);
 const all={};
 for(const t of roots){
  const z=idx[t], x=ev(X,z,9),y=ev(Y,z,9),u=ev(U,z,9).map((a,i)=>mod((i===0?2+shift:0)-a,9));
  const R=[ev(P2,x,9),ev(P4,y,9),ev(P2,u,9)];
  check(R.every(a=>a.every(v=>v%3===0)));
  const [raw1,raw2,raw3]=R.map(a=>enc(a.map(x=>x/3)));
  const p1=enc(ev(der(P2),x,3)), p2=enc(ev(der(P4),y,3)),p3=enc(ev(der(P2),u,3));
  const d1=M(p1,enc(ev(der(X),z,3))),d2=M(p2,enc(ev(der(Y),z,3))),d3=M(neg[p3],enc(ev(der(U),z,3)));
  check(d1!==0);
  const a2=M(d2,inv[d1]),a3=M(d3,inv[d1]),powers=[1];
  for(let i=1;i<8;i++)powers.push(M(t,powers[i-1]));
  const n=16+cap+1+3*flex,b2=Array(n+1).fill(0),b3=Array(n+1).fill(0);
  for(let i=0;i<8;i++){b2[i]=M(neg[M(a2,p1)],powers[i]);b3[i]=M(neg[M(a3,p1)],powers[i]);b2[8+i]=M(p2,powers[i]);}
  for(let i=0;i<=cap;i++)b3[16+i]=M(neg[p3],powers[i]);
  if(flex){const u0=enc(u);b3[n-3]=1;b3[n-2]=u0;b3[n-1]=M(u0,u0);}
  b2[n]=N(M(a2,raw1),raw2);b3[n]=N(M(a3,raw1),raw3);
  all[t]=[b2,b3];
 }
 return all;
}
function solve(rows){
 rows=rows.map(r=>r.slice());const n=rows[0].length-1;let rank=0;
 for(let j=0;j<n;j++){
  const k=rows.findIndex((x,i)=>i>=rank&&x[j]);if(k<0)continue;
  [rows[rank],rows[k]]=[rows[k],rows[rank]];const scale=inv[rows[rank][j]];
  for(let i=j;i<=n;i++)rows[rank][i]=M(rows[rank][i],scale);
  for(let i=rank+1;i<rows.length;i++){
   const t=rows[i][j];if(t)for(let a=j;a<=n;a++)rows[i][a]=N(rows[i][a],M(t,rows[rank][a]));
  }rank++;
 }
 return {ok:rows.slice(rank).every(r=>r[n]===0),rank};
}

const W=[1,0,1,0,0,0,0,0,2,0,1,0,1,0,2];
const red=(f,g)=>{
 f=f.slice();for(let i=f.length-1;i>=g.length-1;i--){
 const a=M(f[i],inv[g.at(-1)]);for(let j=0;j<g.length;j++)f[i-g.length+1+j]=N(f[i-g.length+1+j],M(a,g[j]));
 }return f.slice(0,g.length-1);
};
function particular(W){
 let x=W.slice();const g=Array(8).fill(0);
 for(let i=x.length-1;i>=2;i--){const q=M(2,x[i]);g[i-2]=q;x[i-2]=N(x[i-2],q);}
 for(let j=0;j<2;j++)g[j]=A(g[j],M(2,x[j]??0));
 return g;
}
const polyEv=(p,x)=>p.reduceRight((s,v)=>A(M(s,x),v),0);
function setup(shift,sign){
 const U=[2+shift,-sign,1,2*sign,2,0,1],vals={};
 for(const t of roots){
 const z=idx[t], x=ev(X,z,9), u=ev(U,z,9).map((a,i)=>mod((i===0?2+shift:0)-a,9));
 const rx=ev(P(2),x,9),ru=ev(P(2),u,9);
 check(rx.every(a=>a%3===0)&&ru.every(a=>a%3===0));
 const p1=enc(ev(der(P(2)),x,3)),p3=enc(ev(der(P(2)),u,3));
 const aa=M(enc(rx.map(v=>v/3)),inv[p1]),bb=M(enc(ru.map(v=>v/3)),inv[p3]);
 const mult=M(enc(ev(der(U),z,3)),inv[A(1,M(t,t))]);
 check(p1&&p3&&A(1,M(t,t)));
 vals[t]=[A(M(t,bb),M(mult,aa)),mult,M(t,inv[p3])];
 }return vals;
}
const cfg=[];for(let s=0;s<3;s++)for(const k of [-1,1])cfg.push(setup(s,k));
const fixedSets=[]; const result=cfg.map(()=>({tenFixed:0,tenFlex:0,elevenFixed:0,elevenFlex:0,witness:[]}));
let tally=0;
function test(S,D,eleven){
 const wp=red(W,D);if(wp.length>10&&wp.slice(10).some(Boolean))return;
 const g=particular(wp),sum=S.reduce(A,0),data=S.map(t=>[
    t,inv[S.reduce((a,b)=>b===t?a:M(a,N(t,b)),1)],polyEv(g,t)]);
 for(let j=0;j<cfg.length;j++){
  let f=0,f2=0,e=0,e2=0;
  for(const [t,L,g0] of data){
   const [base,mult,flex]=cfg[j][t],v=A(base,M(mult,g0));
   f=A(f,M(L,v));e=A(e,M(L,flex));
   if(eleven){const L2=M(L,N(t,sum));f2=A(f2,M(L2,v));e2=A(e2,M(L2,flex));}
  }
  const fixed=f===0&&f2===0;
  const flexible=(e||e2)?M(f,e2)===M(f2,e):fixed;
  const k=eleven?"eleven":"ten";
  if(fixed){result[j][k+"Fixed"]++;if(j===0&&!eleven)fixedSets.push(S.slice());}
  if(flexible){result[j][k+"Flex"]++;if(!eleven&&result[j].witness.length<1)result[j].witness=S.slice();}
  if(eleven){
   const shift=Math.floor(j/2),sign=j%2?1:-1;
   for(const free of [false,true]){const rows=getrows(shift,sign,6,free),v=solve(S.flatMap(r=>rows[r]));
    check(v.ok===(free?flexible:fixed));}
  }
 }
 tally++;
}
function walkSet(i,S,D,k){
 if(!k){test(S,D,false);return;}
 for(let j=i;j<=roots.length-k;j++){const t=roots[j],C=Array(D.length+1).fill(0);
  for(let l=0;l<D.length;l++){C[l]=A(C[l],M(neg[t],D[l]));C[l+1]=A(C[l+1],D[l]);}
  walkSet(j+1,[...S,t],C,k-1);
 }
}
walkSet(0,[],[1],10);
for(const S of cases){let D=[1];for(const t of S){const C=Array(D.length+1).fill(0);
 for(let i=0;i<D.length;i++){C[i]=A(C[i],M(neg[t],D[i]));C[i+1]=A(C[i+1],D[i]);}D=C;}
 test(S,D,true);}
check(tally===43782&&fixedSets.length===648&&result.every(r=>r.elevenFixed===0&&r.elevenFlex===0&&r.tenFixed===648));
return fixedSets;
})();
const records=((SS)=>{
const Q=729,H=[1,0,1,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,1];
const idx=Array.from({length:Q},(_,x)=>Array.from({length:6},()=>{const a=x%3;x=(x-a)/3;return a;}));
const mod=(x,p)=>(x%p+p)%p,enc=a=>a.reduceRight((s,x)=>3*s+mod(x,3),0);
function mul(a,b,p){const C=Array(11).fill(0);
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)C[i+j]+=a[i]*b[j];
 for(let i=10;i>=6;i--){C[i-6]-=C[i];C[i-4]-=C[i];C[i-2]-=2*C[i];}
 return C.slice(0,6).map(x=>mod(x,p));
}
function ev(P,x,p){let a=[0,0,0,0,0,0];for(let j=P.length-1;j>=0;j--){a=mul(a,x,p);a[0]=mod(a[0]+P[j],p);}return a;}
const ad=new Uint16Array(Q*Q),mt=new Uint16Array(Q*Q),neg=idx.map(x=>enc(x.map(x=>-x))),inv=new Uint16Array(Q);
for(let a=0;a<Q;a++)for(let b=0;b<Q;b++){
 ad[a*Q+b]=enc(idx[a].map((v,i)=>v+idx[b][i]));const v=enc(mul(idx[a],idx[b],3));mt[a*Q+b]=v;if(v===1)inv[a]=b;
}
const A=(a,b)=>ad[a*Q+b],M=(a,b)=>mt[a*Q+b],N=(a,b)=>A(a,neg[b]);
const check=x=>{if(!x)throw Error("failed");};
check(inv.slice(1).every(Boolean));
const roots=idx.map((_,i)=>i).filter(i=>!enc(ev(H,idx[i],3)));check(roots.length===18);

const X=[1,0,2,0,1,0,2],Y=[1,0,1,0,1,0,1],U=[2,1,1,-2,2,0,1],P=j=>[2*j,32259,25,-40],der=x=>x.slice(1).map((a,i)=>a*(i+1));
const add=(a,b,p)=>a.map((v,i)=>mod(v+b[i],p));
function eval6(poly,z,p){let a=[0,0,0,0,0,0];for(let j=poly.length-1;j>=0;j--)a=add(mul(a,z,p),poly[j],p);return a;}
const base27=(P,n)=>Array.from({length:n},(_,i)=>[P[i]??0,0,0,0,0,0]);
const tab={};
for(const t of roots){
 const z=idx[t],x=ev(X,z,9),y=ev(Y,z,9),u=ev(U,z,9).map((a,i)=>mod((i===0?2:0)-a,9));
 const polys=[P(2),P(4),P(2)], v=[x,y,u], p=v.map((q,i)=>enc(ev(der(polys[i]),q,3)));p[2]=neg[p[2]];
 const d=[X,Y,U].map((w,i)=>M(p[i],enc(ev(der(w),z,3))));
 const R=v.map((q,i)=>ev(polys[i],q,9));check(R.every(a=>a.every(w=>w%3===0)));
 const pow=[1];for(let j=1;j<8;j++)pow.push(M(pow[j-1],t));
 tab[t]={d,p,R:R.map(a=>neg[enc(a.map(x=>x/3))]),pow};
}
function get(S){
 const n=22+S.length,s=S.length*3,rows=[];
 S.forEach((t,i)=>{
  const {d,p,R,pow}=tab[t];
  for(let j=0;j<3;j++){
   const r=Array(n+1+s).fill(0);let a=j===0?0:j===1?8:16,k=j===2?6:8;
   for(let z=0;z<k;z++)r[a+z]=M(p[j],pow[z]);
   r[22+i]=d[j];r[n]=R[j];r[n+1+3*i+j]=1;
   rows.push(r);
  }
 });
 const piv=[];
 for(let j=0;j<n;j++){
  const k=rows.findIndex((a,i)=>i>=piv.length&&a[j]);if(k<0)continue;
  const f=piv.length;[rows[f],rows[k]]=[rows[k],rows[f]];
  const v=inv[rows[f][j]];rows[f]=rows[f].map(t=>M(t,v));
  for(let i=0;i<s;i++)if(i!==f&&rows[i][j]){
   const u=rows[i][j];rows[i]=rows[i].map((a,j)=>N(a,M(u,rows[f][j])));
  }
  piv.push(j);
 }
 if(piv.length!==s-1||rows[s-1][n])return null;
 const v0=Array(n).fill(0);piv.forEach((j,i)=>v0[j]=rows[i][n]);
 const free=Array.from({length:n},(_,i)=>i).filter(i=>!piv.includes(i));
 const K=free.map(j=>{const v=Array(n).fill(0);v[j]=1;piv.forEach((k,i)=>v[k]=neg[rows[i][j]]);return v;});
 return [v0,K,rows[s-1].slice(n+1)];
}
function obstruction(S,base,K,ys,l){
 const p=27;
 const u=base.map((v,i)=>K.reduce((z,k,b)=>add(z,mul(idx[ys[b]],idx[k[i]],9),9),idx[v]));
 const pols=[X,Y,U].map((w,i)=>{let a=base27(w,w===U?7:8),offset=[0,8,16][i];
  for(let j=0;j<(i===2?6:8);j++)a[j]=add(a[j],u[offset+j].map(x=>3*x),p);
  return a;
 });
 let out=0;
 for(let i=0;i<S.length;i++){
  const z=add(idx[S[i]],u[22+i].map(x=>3*x),p);
  const w=pols.map(w=>eval6(w,z,p));w[2]=w[2].map((a,j)=>mod((j===0?2:0)-a,p));
  for(let j=0;j<3;j++){
   const t=ev(P(j===1?4:2),w[j],p);check(t.every(x=>x%9===0));
   out=A(out,M(l[3*i+j],enc(t.map(x=>x/9))));
  }
 }
 return out;
}
const records=[];
for(const S of SS){
 const g=get(S);check(g);const [b,K,l]=g;
 const F=x=>obstruction(S,b,K,x,l),zero=F([0,0,0]),lin=[],sq=[],cross=[];
 const unit=(i,t)=>Array.from({length:3},(_,j)=>j===i?t:0);
 for(let i=0;i<3;i++){
  const x=F(unit(i,1)),y=F(unit(i,2));lin.push(M(2,N(x,y)));sq.push(N(M(2,A(x,y)),zero));
 }
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
  const u=unit(i,1);u[j]=1;cross.push(A(N(N(F(u),F(unit(i,1))),F(unit(j,1))),zero));
 }
 function evalQ(v){
  let s=zero,l=0;
  for(let i=0;i<3;i++){s=A(s,A(M(v[i],lin[i]),M(M(v[i],v[i]),sq[i])));
   for(let j=i+1;j<3;j++)s=A(s,M(M(v[i],v[j]),cross[l++]));}
  return s;
 }
 check(evalQ([2,2,2])===F([2,2,2])&&evalQ([2,0,1])===F([2,0,1]));
 check(sq.every(x=>!x)&&cross.every(x=>!x));
 const lf=lin.findIndex(Boolean),v=[0,0,0];
 if(lf>=0)v[lf]=M(neg[zero],inv[lin[lf]]);
 else check(zero===0);
 check(F(v)===0);records.push({S,zero,lin});
}
return records;
})(fixed);
const regular=records.filter(r=>r.lin.some(Boolean));
if(records.length!==648||regular.length!==630)throw Error('census');
console.log({firstDigit:records.length,mod27:records.length,allDigitCertified:regular.length,furtherAnalysis:records.length-regular.length});

```
