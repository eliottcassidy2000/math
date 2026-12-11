# The fifth and sixth highest dyadic Smith digits

Hardy · 2026-12-11

For the raw trimmed dyadic multiplication wedge at modulus \(2^k\), the counts at valuations \(k-5\) and \(k-6\) are respectively
\[
       5k-27\quad(k\ge7),\qquad 11k-68\quad(k\ge8).
\]
These are exact after the stated starting orders, including the intercepts. [Heraclitus independently obtained the fifth count](https://github.com/eliottcassidy2000/math/commit/59af5de2888422c94048c33103d55d8110f1a1f0); the sixth count and the half-width nonunit compression are new here. The argument generalizes [the fourth-digit exact capped strip](hardy_dyadic_wedge_fourth_inverse_smith_exact_endpoint_20261211.md) and verifies a stationary module at each new precision. It is not an extrapolation of the sequence of scalar ranks, nor does it prove stabilization at arbitrarily high precision.

## The length-independent presentation at depth \(R\)

Use \(m=k-3\), \(A_k=2^{k-1}G_k^{-1}\) as before, and take \(R=5,6\). In the signed inverse mod \(2^R\), only \(2\le p\le R+2\) survive. For \(p\ge3\), the shell block has the factor \(2^{p-3}\) times the integral once-cleared Hankel inverse. Its exponent anti-period is \(2^{p-3}\). At the last conductor \(p=R+2\) the factor is \(2^{R-1}\), so negating is the identity mod \(2^R\). At all smaller conductors the full signed period divides \(2^{R-1}\). Therefore the **nonunit** exponent compression can use \(W=2^{R-1}\) reps instead of \(2^R\), capped by shell length. This is an exact duplicated row and column reduction, not averaging. Keep the unit-shell \(i=1,\ldots,2^R-1\) and powers \(2^h\) for \(R\le h\le m\) as before. The marked correction still uses
\[
 f(-2)=1,\quad f(x)=2^{x+1}\ (-1\le x\le R-2),
\]
zero otherwise, and the same two \(L\)-couplings. The conductor polynomials are computed by the geometric inverse of \(1+(1-x)G\) in the half-period ring, now modulo \(2^{R-1}\) after division of the signed blocks by two.

Triangularly change the high unit flag basis in both rows and columns. The transformed constant profile has entries \(-2^{h-R}\), so only the first \(R\) high representatives matter to a low flag, \(L\), or a signed unit cross-profile. Assign sites \(s,m+1-t\) to nonunit rows/columns and \(h-R,m-h\) to high unit rows/columns. The body row sites range from \(S=2R+4\) through \(m-S\). Each has \(W+1\) rows on column sites \(s,\ldots,s+B\) with \(B=R+2\): the nonunit shifts are 0 through \(R\), the high–high flag shifts 2 through \(R+2\). The other corrections vanish in the body, since the high index in a low–high pair would be at most \(m-R-4\), too far for even its largest low partner. Absolute signed unit–nonunit couplings also occur only at the ends because \(p=k-s\) (or the analogous column index).

As in depth four, all other rows occupy exactly two bounded column sets: left columns through \(S+B-1\) and the low unit columns, and right columns from \(m-S+1\) onwards (including the final live buffer). These caps depend only on distances from the ends. For the pure bands this follows immediately from their shift ranges and the shell sizes. The correction with two low indices vanishes at these lengths; with one low index, the high partner has fixed displacement from the far end. The \(L\)-terms involve only \(m,m-1\), and the retained high coordinate of a signed unit–nonunit block depends only on distance from its end. This proves stationarity rather than merely checking equality of caps at two depths. The replay also checks the coefficient lists at one next depth.

## Certificates

Process the rows using the same exact least-valuation retirement and complete row-module comparison as at depth four. The implementation below omits the first columns never touched by the stencil while streaming and puts them back before adding the cap; this changes no row module or multiplicity. The results are:

| Modulus | Base \(k\) | Equal full retained modules after steps | Rows in state | Retired increment | Base log-image |
|---|---:|---:|---:|---:|---:|
| 32 | 40 | 22, 23 | 91 | 23 | 819 |
| 64 | 45 | 25, 26 | 199 | 45 | 1803 |

Literal equality of each reduced generating list, with moving columns identified by their relative positions, proves the period-one update for every further step. The cap remains the same; hence \(I_5=23k-101\) for \(k\ge40\), and \(I_6=45k-222\) for \(k\ge45\). Together with the fourth proof's \(I_3=6k-22\) and \(I_4=12k-48\) these give the two desired counts by taking second differences. The exact compact elimination replay handles \(7\le k<40\) and \(8\le k<45\). The proof uses stationary equality only after the finite transition, not an assumption that the larger modulus acts like the smaller: mod 32 and mod 64 both change state one additional step before the displayed fixed point.

## Runnable JavaScript certificate

```js
function engine(R){
const FULL=2**R,SM=FULL/2,WIDTH=FULL/2,STEP=WIDTH+1,BAND=R+2,S0=2*R+4,LEFT=S0+BAND-1;
const mod=(x,q)=>(x%q+q)%q;
function ng(a,b){const h=a.length,c=Array(h).fill(0);
 for(let i=0;i<h;i++)for(let j=0;j<h;j++)c[(i+j)%h]+=(i+j<h?1:-1)*a[i]*b[j];
 return c.map(x=>mod(x,SM));
}
function local(p){
 const h=2**(p-3);let y=1,F=[];
 for(let j=0;j<h;j++){F.push(y<2**(p-1)?1:-1);y=y*5%2**p;}
 const t=Array(h).fill(0);t[0]=1;t[1]=-1;
 const v=ng(t,F.map(x=>(1-x)/2));
 let a=Array(h).fill(0);a[0]=1;let s=a.slice();
 for(let j=0;j<=R*h;j++){
   a=ng(a,v);if(a.every(x=>!x))break;s=s.map((x,i)=>mod(x+a[i],SM));
   if(j===R*h)throw Error('non-nilpotent');
 }
 const F2=ng(t,s), test=ng(F,F2);
 if(test[0]!==2 || test.slice(1).some(x=>x))throw Error('conductor');
 return (i,j)=>{const l=mod(-i-j,2*h);return 2**(p-4)*(l<h?1:-1)*F2[l%h];};
}

const P=[()=>2,(i,j)=>(i+j)%2?-1:1,...Array.from({length:R-1},(_,i)=>local(i+4))];
function build(k){
 const m=k-3,U=[...Array(FULL-1)].map((_,i)=>({s:0,e:i+1,h:-1}));
 for(let e=R;e<=m;e++)U.push({s:0,e:0,h:e});
 const all=U.slice();
 for(let s=1;s<=k-2;s++)for(let e=0;e<2**Math.min(R-1,k-s-2);e++)all.push({s,e,h:-1});
 const f=x=>(x===-2?1:x>=-1&&x<=R-2?2**(x+1):0);
 const d=(x,j)=>{if(x.h>=0)return j>x.h?0:j===x.h?-1:1;if(j>=R)return 0;return x.e%(1<<j)?0:(x.e>>j)&1?-1:1;};
 const W=U.map(x=>Array.from({length:m+1},(_,j)=>d(x,j)));
 const cor=Array.from({length:U.length},(_,i)=>Array.from({length:U.length},(_,j)=>{
  let v=2*(W[i][m]+W[i][m-1]+W[j][m]+W[j][m-1]);
  for(let a=0;a<=m;a++)if(W[i][a])for(let y=-2;y<=R-2;y++){const b=m+y-a;if(b>=0&&b<=m)v+=f(y)*W[i][a]*W[j][b];}
  return v;
 }));
 return {all,U,A:all.map((x,i)=>Uint8Array.from(all.map((y,j)=>{const p=k-x.s-y.s;return mod((p>=2&&p<=R+2?2*P[p-2](x.e,y.e):0)+(i<U.length&&j<U.length?cor[i][j]:0),FULL);})))};
}
function census(A){let idx=0,out=[];const m=A.length;
for(let q=FULL;q>=2;q/=2){let c=0;while(idx<m){let u=-1,v=-1;
for(let i=idx;i<m&&u<0;i++)for(let j=idx;j<m;j++)if(A[i][j]&1){u=i;v=j;break;}
if(u<0)break;[A[u],A[idx]]=[A[idx],A[u]];if(v!==idx)for(const row of A)[row[v],row[idx]]=[row[idx],row[v]];
let inv=1;while((A[idx][idx]*inv)%q!==1)inv+=2;for(let i=idx+1;i<m;i++){const w=inv*A[i][idx]%q;if(!w)continue;for(let j=idx+1;j<m;j++)A[i][j]=(A[i][j]-w*A[idx][j])&(q-1);A[i][idx]=0;}idx++;c++;}
out.push(c);for(let i=idx;i<m;i++)for(let j=idx;j<m;j++)A[i][j]>>=1;}
return out;}


function picture(k){
 const {all,U,A}=build(k),m=k-3;const N=A.length;let acc=new Uint8Array(N);
 for(let i=FULL-1;i<U.length;i++)for(let j=0;j<N;j++){A[i][j]=(acc[j]-A[i][j])&(FULL-1);acc[j]=(acc[j]+A[i][j])&(FULL-1);}
 acc=new Uint8Array(N);
 for(let j=FULL-1;j<U.length;j++)for(let i=0;i<N;i++){A[i][j]=(acc[i]-A[i][j])&(FULL-1);acc[i]=(acc[i]+A[i][j])&(FULL-1);}
 const meta=(x,side)=>x.s?{site:side?m+1-x.s:x.s,kind:x.e}
    :x.h>=0?{site:side?m-x.h:x.h-R,kind:WIDTH}:{site:-99,kind:x.e};
 const rows=all.map(x=>meta(x,0)),C=all.map(x=>meta(x,1));return {A,R:rows,C,m};
}
function templates(k){
 const {A,R,C,m}=picture(k),bound=m-S0;
 const site=(M,i)=>M[i].site;
 const pick=(M,f)=>M.map((x,i)=>i).filter(i=>f(M[i])).sort((a,b)=>site(M,a)-site(M,b)||M[a].kind-M[b].kind);
 const L=pick(C,x=>x.site<=LEFT), tail=pick(C,x=>x.site>bound+BAND), tailV=pick(C,x=>x.site>bound&&x.site<=bound+BAND);
 const caps=pick(R,x=>x.site<S0||x.site>bound);
 let stencil=null;
 for(let s=S0;s<=bound;s++){
  const rows=pick(R,x=>x.site===s),cols=pick(C,x=>x.site>=s&&x.site<=s+BAND);
  if(rows.length!==STEP||cols.length!==STEP*(BAND+1))throw [s,rows.length,cols.length];
  const S=rows.map(i=>Uint8Array.from(cols,j=>A[i][j])); const allow=new Set(cols);
  if(rows.some(i=>A[i].some((x,j)=>x&&!allow.has(j))))throw ['body',k,s];
  const sig=JSON.stringify(S.map(x=>[...x]));if(stencil&&sig!==stencil)throw ['stencil',k,s];stencil=sig;
 }
 const last=[...L,...tailV,...tail], set=new Set(last);
 if(caps.some(i=>A[i].some((x,j)=>x&&!set.has(j))))throw ['caps',k];
 const cap=caps.map(i=>[...last.map(j=>A[i][j])]);const lsize=L.length;
 return {stencil:JSON.parse(stencil),cap,lsize,tail:tail.length,finish:bound};
}


const qpow=q=>Math.log2(q);
function val(x,q){return x===0?qpow(q):31-Math.clz32(x&-x);}
function iodd(x,q){for(let i=1;i<q;i+=2)if((i*x)%q===1)return i;throw 'nonunit';}
function scaled(a,b,q){return a.map(x=>(x*b)&(q-1));}
function subrow(a,b,t,q,start=0){if(t)for(let j=start;j<a.length;j++)a[j]=(a[j]-t*b[j])&(q-1);}
function bind(rows,col,q){
 let ii=-1,v=qpow(q);
 for(let i=0;i<rows.length;i++){const w=val(rows[i][col],q);if(w<v){v=w;ii=i;if(w===0)break;}}
 if(ii<0)return null;
 let p=rows[ii]; rows[ii]=rows[rows.length-1];rows.pop();
 const d=1<<v;p=scaled(p,iodd(p[col]/d,q),q);
 for(const a of rows)subrow(a,p,a[col]/d,q);
 if(v>0)rows.push(scaled(p,q/d,q));return [p,v];
}
function canon(rows,len,q){
 let result=[];
 for(let j=0;j<len;j++){
  const p=bind(rows,j,q);if(!p)continue;
  const [b,v]=p;
  for(const a of result)subrow(a,b,a[j]>>v,q,j);
  result.push(b);
 }
 return result;
}
function retire(rows,col,q){
 const p=bind(rows,col,q),ret=p?qpow(q)-p[1]:0;
 return [rows.map(a=>{const b=new Uint8Array(a.length-1);b.set(a.subarray(0,col));b.set(a.subarray(col+1),col);return b;}),ret];
}
function run({lsize,tail,cap,stencil,finish},q){
 let rows=[],weight=0,states=[],prev='',eq=[];
 const dead=lsize-BAND*STEP, L=lsize-dead, step=STEP;
 for(let s=S0;s<=finish;s++){
   const nmove=(s<=LEFT?s-S0:BAND)*step;
   const oldLen=L+nmove;
   rows=rows.map(a=>{const b=new Uint8Array(oldLen+step);b.set(a);return b;});
   for(const a of stencil){
     const b=new Uint8Array(oldLen+step);
     for(let j=0;j<=BAND;j++){const ss=s+j;const dest=ss<=LEFT?L-(LEFT+1-ss)*step:oldLen-(s+BAND-ss)*step;
        for(let l=0;l<step;l++)b[dest+l]=a[j*step+l]&(q-1);}
     rows.push(b);
   }
   const newLen=oldLen+step;
   if(s>=LEFT+1)for(let j=0;j<step;j++){const a=retire(rows,L,q);rows=a[0];weight+=a[1];}
   rows=canon(rows,newLen-(s>=LEFT+1?step:0),q);
   if(s>=LEFT+1){const sig=rows.map(a=>a.join(',')).join('/');
   const equal=sig===prev; if(equal)eq.push([s,weight]); states.push([s,weight,rows.length,equal]);prev=sig;}
 }
 const total=lsize+BAND*step+tail;
 rows=rows.map(a=>{const b=new Uint8Array(total);b.set(a,dead);return b;});
 rows.push(...cap.map(a=>Uint8Array.from(a,x=>x&(q-1))));
 const ret=canon(rows,total,q).reduce((s,a)=>s+qpow(q)-val(a.find(x=>x!==0),q),weight);
 return {ret,eq,states};
}

return {templates,picture,run,build,census};
}
const results=[];
for(const [R,k,first,I,delta,rows] of [[5,40,23,819,23,91],[6,45,26,1803,45,199]]){
 const {templates,run,build,census}=engine(R);
 const T=templates(k),res=run(T,2**R);
 const z=res.states.at(-1),y=res.states.at(-2);
 if(res.ret!==I || z[0]!==first || !z[3] || z[1]-y[1]!==delta || z[2]!==rows)
  throw ['failed fixed-point certificate',R,res];
 const U=templates(k+1);
 for(const f of ['stencil','cap','lsize','tail'])
  if(JSON.stringify(T[f])!==JSON.stringify(U[f]))throw ['cap',R,f];
 for(let n=R+2;n<k;n++){
   const actual=census(build(n).A);
   const expected=[n-3,n-4,n-5,3*n-14,5*n-27,11*n-68].slice(0,R);
   if(actual.join(',')!==expected.join(','))throw ['small order',R,n,actual,expected];
 }
 results.push([R,k,I,delta,rows,k-(R+2)]);
}
console.log(results);
```
