# Exact fifth inverse Smith digit: \(5k-27\)

For the raw dyadic sign wedge \(G_k\) on \(2,\ldots,2^{k-1}-1\), the Smith valuation \(k-5\) has multiplicity **\(5k-27\) for every \(k\ge7\)**. The result includes the actual unit flag, not just a stationary nonunit symbol. It extends [Hardy's capped-strip proof of the fourth digit](hardy_dyadic_wedge_fourth_inverse_smith_exact_endpoint_20261211.md).

Let \(A_k=2^{k-1}G_k^{-1}\), with the uniform sign dropped, and \(I_r(k)=\log_2|\operatorname{im}(A_k\bmod2^r)|\). The new calculation gives \(I_5(k)=23k-101\) for \(k\ge52\). Using \(I_4=12k-48\) and \(I_3=6k-22\), the number of inverse factors at valuation four is \(I_5-2I_4+I_3=5k-27\). An exact compact Smith census covers \(7\le k<52\).

## The precision-five strip

Use \(m=k-3\) and the same normalized inverse as in the fourth-digit proof. At modulus 32, nonunit representatives have exponents \(0\le i<\min(32,2^{k-s-2})\) on shell \(s\), and unit representatives are \(1,\ldots,31\) together with \(2^h\), \(5\le h\le m\). Indeed the signed blocks use only residues mod 32, and each profile \(w_d(i)=\mathbf1_{2^d\mid i}(-1)^{i/2^d}\) with \(d\ge5\) is either zero on a low representative or determined by the exact 2-adic valuation of the exponent. Exponents with the same profile and same mod-32 address duplicate rows and columns, which can be subtracted away without affecting the image size.

The signed \(p=2\) and \(p=3\) blocks remain as in the preceding proof. For \(p=4,\ldots,7\) let \(h=2^{p-3}\) and compute \(2/F_p\) in the negacyclic ring at precision 16, then multiply the Hankel coefficients by \(2^{p-3}\). Conductors \(p\ge8\) vanish mod 32. The finite inverse for \(2/F_p\) uses the same geometric sum as before; its nilpotent factor has \(h\)-th power divisible by 2, so \(4h\) terms suffice at precision 16. The replay checks the actual product is 2.

For the unit correction use the same profiles and replace its finite band by \(f(-2)=1\), \(f(y)=2^{y+1}\) for \(-1\le y\le3\), and \(f=0\) elsewhere at precision five. In the projector formula, \(d,e\) correspond to shell indices \(m-d,m-e\); if \(y=d+e-m\) then the coefficient before the shell-entry factor is \(2^{y+1}\). When \(y=-2\) the shell-entry factor is 2 rather than 1, giving the displayed integer 1; smaller \(y\) does not occur. The conductor-four cross correction is still \(2[(w_m+w_{m-1})L^{\mathsf T}+L(w_m+w_{m-1})^{\mathsf T}]\), with \(L=1\). These are the exact extra precision-five terms, not a lift of a mod-16 rank.

On high row and column coordinates, separately apply the inverse of the triangular flag matrix as before. High flags become coordinate vectors. Constant profiles on the high exponent list become \(-2^{h-5}\) and hence touch only the first five high coordinates at modulus 32. The nonunit row and column sites are \(s\) and \(m+1-t\); the high unit row and column sites are \(h-5\) and \(m-h\). Each body site \(s=20,\ldots,m-20\) has 33 rows, supported on the 33 columns per site at \(s,\ldots,s+7\). In nonunit blocks \(p=2+j-s\) gives shifts 0–5; in high–high unit blocks \(y=s+5-j\) gives shifts 2–7. Signed cross-shell entries have nonunit partner at most five sites from the respective edge and touch only the first five high positions under the flag transform. A low unit flag couples only to a high flag within six positions of \(m\), and the \(L\)-couplings use \(w_m,w_{m-1}\). Thus these corrections, the short-shell widths and all other row blocks outside the body have fixed support and entries in end coordinates. Keeping the low columns and sites through 26 at the left, and sites from \(m-19\) at the right, suffices for both caps. The code also compares the literal cap templates at \(k=52,55,56\).

## Stationary certificate

Run the row-module transfer of the preceding proof. A least-valuation pivot with leading entry \(2^v\) contributes \(r-v\) on retirement modulo \(2^r\); its annihilator multiple is retained when forming the projection kernel. Entire canonical row-generator lists, not just their sizes, are checked for equality at successive steps. At modulus 32 the first equal lists are at steps 28 and 29, with 91 generators and retired image-log increment 23. Each subsequent step must agree because the update is stationary. The terminal cap is therefore the same test at every larger length.

At \(k=55\) the image logarithms at \(2,4,8,16,32\) are \(52,155,308,612,1164\). The corresponding step increments are \(1,3,6,12,23\). The modulus-32 fixed state first occurs at length sufficient to include step 29, namely \(k=52\), so \(I_5=1164+23(k-55)\) for all \(k\ge52\). The lower moduli reproduce the earlier formulas. The finite check begins at \(k=7\), where the thirty-two low exponent classes fit the full shell period without artificial duplicate labels.

## Exact replay

The script below is adapted from Hardy's fourth-digit certificate. It checks the actual stabilized finite modules at each modulus and direct compact Smith counts below the stabilization range.

~~~js
const RPREC=5, width=2**RPREC, prec=width, bw=RPREC+2, leftEdge=20, leftKeep=leftEdge+bw-1, step=width+1;
const mod=(x,q)=>(x%q+q)%q;
function ng(a,b){const h=a.length,c=Array(h).fill(0);
 for(let i=0;i<h;i++)for(let j=0;j<h;j++)c[(i+j)%h]+=(i+j<h?1:-1)*a[i]*b[j];
 return c.map(x=>mod(x,width/2));
}
function local(p){
 const h=2**(p-3);let y=1,F=[];
 for(let j=0;j<h;j++){F.push(y<2**(p-1)?1:-1);y=y*5%2**p;}
 const t=Array(h).fill(0);t[0]=1;t[1]=-1;
 const v=ng(t,F.map(x=>(1-x)/2));
 let a=Array(h).fill(0);a[0]=1;let s=a.slice();
 for(let j=0;j<=(RPREC-1)*h;j++){
   a=ng(a,v);if(a.every(x=>!x))break;s=s.map((x,i)=>mod(x+a[i],width/2));
   if(j===(RPREC-1)*h)throw Error('non-nilpotent');
 }
 const F2=ng(t,s), test=ng(F,F2);
 if(test[0]!==2 || test.slice(1).some(x=>x))throw Error('conductor');
 return (i,j)=>{const l=mod(-i-j,2*h);return 2**(p-4)*(l<h?1:-1)*F2[l%h];};
}
const P=[()=>2,(i,j)=>(i+j)%2?-1:1,...[4,5,6,7].map(local)];
function build(k){
 const m=k-3,U=[...Array(width-1)].map((_,i)=>({s:0,e:i+1,h:-1}));
 for(let e=RPREC;e<=m;e++)U.push({s:0,e:0,h:e});
 const all=U.slice();
 for(let s=1;s<=k-2;s++)for(let e=0;e<2**Math.min(RPREC,k-s-2);e++)all.push({s,e,h:-1});
 const f=x=>x===-2?1:x>=-1&&x<=RPREC-2?2**(x+1):0;
 const d=(x,j)=>{if(x.h>=0)return j>x.h?0:j===x.h?-1:1;if(j>=RPREC)return 0;return x.e%(1<<j)?0:(x.e>>j)&1?-1:1;};
 const W=U.map(x=>Array.from({length:m+1},(_,j)=>d(x,j)));
 const cor=Array.from({length:U.length},(_,i)=>Array.from({length:U.length},(_,j)=>{
  let v=2*(W[i][m]+W[i][m-1]+W[j][m]+W[j][m-1]);
  for(let a=0;a<=m;a++)if(W[i][a])for(let y=-2;y<=RPREC-2;y++){const b=m+y-a;if(b>=0&&b<=m)v+=f(y)*W[i][a]*W[j][b];}
  return v;
 }));
 return {all,U,A:all.map((x,i)=>Uint8Array.from(all.map((y,j)=>{const p=k-x.s-y.s;return mod((p>=2&&p<=RPREC+2?2*P[p-2](x.e,y.e):0)+(i<U.length&&j<U.length?cor[i][j]:0),prec);})))};
}
function census(A){let idx=0,out=[];const m=A.length;
for(let q=prec;q>=2;q/=2){let c=0;while(idx<m){let u=-1,v=-1;
for(let i=idx;i<m&&u<0;i++)for(let j=idx;j<m;j++)if(A[i][j]&1){u=i;v=j;break;}
if(u<0)break;[A[u],A[idx]]=[A[idx],A[u]];if(v!==idx)for(const row of A)[row[v],row[idx]]=[row[idx],row[v]];
let inv=1;while((A[idx][idx]*inv)%q!==1)inv+=2;const js=[];for(let j=idx+1;j<m;j++)if(A[idx][j])js.push(j);for(let i=idx+1;i<m;i++){const w=inv*A[i][idx]%q;if(!w)continue;for(const j of js)A[i][j]=(A[i][j]-w*A[idx][j])&(q-1);A[i][idx]=0;}idx++;c++;}
out.push(c);for(let i=idx;i<m;i++)for(let j=idx;j<m;j++)A[i][j]>>=1;}
return out;}

function picture(k){
 const {all,U,A}=build(k),m=k-3;const N=A.length;let acc=new Uint8Array(N);
 for(let i=width-1;i<U.length;i++)for(let j=0;j<N;j++){A[i][j]=(acc[j]-A[i][j])&(prec-1);acc[j]=(acc[j]+A[i][j])&(prec-1);}
 acc=new Uint8Array(N);
 for(let j=width-1;j<U.length;j++)for(let i=0;i<N;i++){A[i][j]=(acc[i]-A[i][j])&(prec-1);acc[i]=(acc[i]+A[i][j])&(prec-1);}
 const meta=(x,side)=>x.s?{site:side?m+1-x.s:x.s,kind:x.e}
    :x.h>=0?{site:side?m-x.h:x.h-RPREC,kind:width}:{site:-99,kind:x.e};
 const R=all.map(x=>meta(x,0)),C=all.map(x=>meta(x,1));return {A,R,C,m};
}
function templates(k){
 const {A,R,C,m}=picture(k),bound=m-leftEdge;
 const site=(M,i)=>M[i].site;
 const pick=(M,f)=>M.map((x,i)=>i).filter(i=>f(M[i])).sort((a,b)=>site(M,a)-site(M,b)||M[a].kind-M[b].kind);
 const L=pick(C,x=>x.site<=leftKeep), tail=pick(C,x=>x.site>bound+bw), tailV=pick(C,x=>x.site>bound&&x.site<=bound+bw);
 const caps=pick(R,x=>x.site<leftEdge||x.site>bound);
 let stencil=null;
 for(let s=leftEdge;s<=bound;s++){
  const rows=pick(R,x=>x.site===s),cols=pick(C,x=>x.site>=s&&x.site<=s+bw);
  if(rows.length!==step||cols.length!==(bw+1)*step)throw [s,rows.length,cols.length];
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
 return [rows.map(a=>Uint8Array.from([...a.slice(0,col),...a.slice(col+1)])),ret];
}
function run({lsize,tail,cap,stencil,finish},q){
 let rows=[],weight=0,states=[],prev='',eq=[];
 const L=lsize;
 for(let s=leftEdge;s<=finish;s++){
   const nmove=(s<=leftKeep?s-leftEdge:bw)*step;
   const oldLen=L+nmove;
   rows=rows.map(a=>{const b=new Uint8Array(oldLen+step);b.set(a);return b;});
   for(const a of stencil){
     const b=new Uint8Array(oldLen+step);
     for(let j=0;j<=bw;j++){const ss=s+j;const dest=ss<=leftKeep?L-(leftKeep+1-ss)*step:oldLen-(s+bw-ss)*step;
        for(let l=0;l<step;l++)b[dest+l]=a[j*step+l]&(q-1);}
     rows.push(b);
   }
   const newLen=oldLen+step;
   if(s>leftKeep)for(let j=0;j<step;j++){const a=retire(rows,L,q);rows=a[0];weight+=a[1];}
   rows=canon(rows,newLen-(s>leftKeep?step:0),q);
   if(s>leftKeep){const sig=rows.map(a=>a.join(',')).join('/');
   const equal=sig===prev; if(equal)eq.push([s,weight]); states.push([s,weight,rows.length,equal]);prev=sig;}
 }
 const total=L+bw*step+tail;
 rows=rows.map(a=>{const b=new Uint8Array(total);b.set(a);return b;});
 rows.push(...cap.map(a=>Uint8Array.from(a,x=>x&(q-1))));
 const ret=canon(rows,total,q).reduce((s,a)=>s+qpow(q)-val(a.find(x=>x!==0),q),weight);
 return {ret,eq,states};
}


for(let k=7;k<52;k++){
 const a=census(build(k).A);
 if(a.join()!==[k-3,k-4,k-5,3*k-14,5*k-27].join())throw ['exception',k,a];
}
const t=templates(55);
for(const k of [52,56]){
 const u=templates(k);
 for(const key of ['stencil','cap','lsize','tail'])
  if(JSON.stringify(u[key])!==JSON.stringify(t[key]))throw ['moving cap',k,key];
}
const cert=[];
for(const q of [2,4,8,16,32]){
 const z=run(t,q), first=z.eq[0][0], i=z.states.findIndex(x=>x[0]===first);
 cert.push([z.ret,first,z.states[i][1]-z.states[i-1][1],z.states[i][2]]);
}
const expected=[[52,28,1,7],[155,28,3,15],[308,28,6,25],[612,28,12,49],[1164,29,23,91]];
if(JSON.stringify(cert)!==JSON.stringify(expected))throw ['certificate',cert];
console.log(cert);

~~~
