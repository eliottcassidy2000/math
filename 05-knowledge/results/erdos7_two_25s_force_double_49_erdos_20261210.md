# Erdős #7: the mod-49 primary is in a double column on the two-25 leaf

**Proved.** In the [all-smooth seven-extra shallow chart](erdos7_two_25s_force_rows_and_125_erdos_20261210.md) with extras \(5,5,7,7,25,25,35\), the pure mod-49 primary must hit one of the two double columns. In particular it cannot miss the surviving grid or hit one of the two columns present only in the narrow row. The remaining chart also forces both mixed primaries 175 and 245 to hit its grid, with their combined union mass greater than .00615. This is not a contradiction to the entire two-25 branch or a solution of [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

The earlier chart fixes the wide and narrow 5-adic row widths at \(25/125\) and \(9/125\) after the narrow mod-125 cut. If mod 49 is ineffective in this chart, put an artificial mod-49 cut in a narrow-only column; if it actually hits such a column, use that cut. Either version has the same five-component law with unnormalized weights \(175,63,175,117,63\) in units of \(1/6125\). Its smooth survivor has absolute mass at least
\[
L=\frac{593}{6125}-\frac{27}{49\cdot500}-\frac{34}{125\cdot294}
-\left(\frac1{24}-\frac1{35}\right).
\]
The proof below contradicts this entire single-column case, including the artificial completion.

## Dilated marked bank, same two-region geometry

Use the complementary-region min-cut from the [forced-row proof](erdos7_two_25s_force_rows_and_125_erdos_20261210.md). Retain the same two regions and the same early-coordinate comparison. In the double columns, wide-only 5-suffixes have weights \(112,112\): their 5-depth is fixed at one, and the 7-depth is respectively full-positive and zero. In narrow-only columns the total weight is \(117\), with the narrow restricted 5-law and zero 7-depth. These regions still constrain a particular marked rule to be absent on one side or the other.

At late stage \(p\), mark the cofactors \(5d p^j\) for \(1\le j\le3\). Only primes from \(11,13,17,19,23,29,31,37\) below \(p\) are allowed in \(d\); the exponents of \(11,13,17\) can be \(0,1,2\), and the others \(0,1\). This is a family of distinct cofactors, each with one fixed original row. The earlier joint-comparison compression preserves their row labels and the appropriate threshold flags \(E_r\ge v_r(d)\). An absent cofactor can again be assigned either row. The only changes to the cut are the larger mark set and its capacity scaling.

In the exact state loop, encode the marked previous depths in mixed radix and list all coordinatewise smaller or equal exponent vectors. If the state divisor count is \(D\), \(h=1000\delta_p\), \(s=p-1\), then the unnormalized clip is \((1000D-hs)_+p^3\), and the three marked capacities are \(1000sp^2,\ 1000sp,\ 1000s\). The common stage divisor after distortion is \(6125(1000-h)sp^3\). As before, compute one minimum across both region allocations, not two separate minima; omit small states only in the lower savings calculation. Stop this saving at \(p=251\).

For the scalar primary comparison keep the old schedule through 1000, use default \(\delta_p=.345\) on previously unlisted primes above 1000 through \(10^5\), and use the [moment-only continuation](erdos7_retune_two_late_fibres_erdos_20261210.md) through \(10^6\) with \(\delta=.45\), then \(\delta=.5\) and the established analytic tail. The scalar upper numerator per conditional unit is \(886883126307498017538731/10^{24}\). In absolute units the certified savings exceed .00423948. Subtracting the savings leaves a strict gap greater than .0000685. Thus the actual mod-49 cut must be in a double column.

## Two mixed primaries must hit the remaining chart

Now take the forced double-column 49 cut. The same marked bank through \(p=83\), with default .330 on unlisted primes above 1000 through \(10^5\), gives a base late bound less marked saving of \(U\), while the ordinary smooth floor is \(L'\). The two smooth labels \(175=25\cdot7\) and \(245=5\cdot49\) were billed at their full masses \(1/175,1/245\) in \(L'\).

Let \(J\) be the absolute Haar mass of the **union** of those two primary labels inside the actual grid after the mod-25, mod-35, mod-125 and mod-49 cuts. Replacing their two full bills by that union improves the lower floor to \(L'+1/175+1/245-J\). Therefore any hypothetical cover must satisfy
\[
J\ \ge\ L'+1/175+1/245-U\ >\ 615/100000 .
\]
This is larger than either individual bound, so both mixed primary labels must actually hit. Moreover, if 245 lies in the narrow row, then 175 cannot use the mod-25 branch in that row which is punctured by 125: these placements have respective masses at most \(9/(125\cdot49)\) and \(4/(125\cdot7)\), whose sum is \(37/6125<615/100000\). The proof keeps their union, so alternative placements that substantially overlap must also satisfy the same lower bound.

## Exact replay

Run in Node.js. This is the same upward-rounded scalar comparison and downward-rounded saving method, with the enlarged mixed-radix mark list. Assertions are all integer tests; the decimal gap is for display only.

~~~js
const Grid=(()=>{
const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi,A,B,den5,mix,seeds=[]){
const Y=100000,M=8192,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const frac=(n,d=1n)=>[n,d],add=([n,d],[v,e])=>[n*e+v*d,d*e],
 mul=([n,d],[v,e])=>[n*v,d*e],sub=([n,d],[v,e])=>[n*e-v*d,d*e],
 sc=([n,d],z)=>[n*z,d];
const acc=(p,mode)=>[den5,mode===2?A:B]; // 1 / surviving axis mass
const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=>{
 if(mode===0)return frac(1n);
 const v=frac(2n**BigInt(m));
 if(mode===3)return v;
 if(mode===1)return shifted(p,2n,m);
 const [d,e]=acc(p,mode),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p,mode);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};
const Href=mix.reduce((s,u)=>s+u[0],0n);
const joint=m=>{
 let Q=frac(0n);
 for(const [w,a,b] of mix)Q=add(Q,sc(mul(moment(a,5n,m),moment(b,7n,m)),w));
 return cd(W*Q[0],Href*Q[1]);
};
let V=new Map(),m1=joint(1),m3=joint(3),T=0n;
for(const [c,a,b] of mix)for(let i=0;i<=E;i++)for(let j=0;j<=E;j++){
 const [n,d]=mul(prob(a,5n,i),prob(b,7n,j)),s=W*c*n/(Href*d);
 if(!s)continue;
 const k=(i+1)*(j+1);
 V.set(k,(V.get(k)??0n)+s);
}
for(const pp of [...seeds,...primes.filter(p=>p>=11&&!seeds.includes(p))]){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=seeds.includes(pp)?BigInt(Math.floor(1000*(pp-2)/pp)):1000n-h,s=p-1n;
 let a1=0n,a3=0n,H=0n;
 for(const [d,w] of V){const z=BigInt(d),v=1000n*z-h*s;a1+=z*w;a3+=z**3n*w;if(v>0n)H+=v*w;}
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 if(!seeds.includes(pp))T+=cd(H,c*s)+(a<z?a:z);
 const den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map(),Eeff=Math.min(E, weights.findLastIndex(w=>w*W>=den));
 for(const [d,w] of V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
  const k=d*(j+1);N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return {W, T,tail,all:T+tail,Href,m3};}




const F=(a,b=1)=>[BigInt(a),BigInt(b)];
const A=([a,b],[c,d])=>[a*d+b*c,b*d], S=([a,b],[c,d])=>[a*d-b*c,b*d];
const M=([a,b],[c,d])=>[a*c,b*d], D=([a,b],[c,d])=>[a*d,b*c];
const lt=([a,b],[c,d])=>a*d<b*c, max=(a,b)=>lt(a,b)?b:a;
const sum=x=>x.reduce(A,F(0)), W0=10n**24n, mixc=S(F(1,24),F(1,35));
const seedU={11:450,13:482,17:510};
function m0(x,y,a,b,d){
 return [[BigInt(x),2,1],[BigInt(y),0,1],[BigInt(x*(a+d-1)),2,0],[BigInt(y*b),4,0],[BigInt(y*(d-1)),0,0]];
}
function smooth(H,D0,Z,deep){return S(S(S(H,D(D0,F(deep?500:100))),D(Z,F(deep?294:42))),mixc);}
function lower(H,D0,Z,X,G,p,deep){
 const L=smooth(H,D0,Z,deep), P=F(p-2,p);
 const C=sum([G,D(D0,F(20)),D(Z,F(7)),D(Z,F(42)),D(X,F(7)),F(1,120),D(X,F(42))]);
 return S(M(L,S(P,F(1,p*(p-1)))),D(C,F(p-1)));
}

return {replay,table,F,S,lt,smooth,m0};
})();
const Clip=(()=>{

function maxflow(G){
 let ans=0n,t=1;
 for(;;){
  const lv=new Int32Array(G.length).fill(-1),Q=[0];lv[0]=0;
  for(let i=0;i<Q.length;i++)for(const [j,,c] of G[Q[i]])if(c>0n&&lv[j]<0){lv[j]=lv[Q[i]]+1;Q.push(j);}
  if(lv[1]<0)return ans;
  const off=new Int32Array(G.length);
  const dfs=(i,u)=>{
   if(i===1)return u;
   for(;off[i]<G[i].length;off[i]++){
    const e=G[i][off[i]],[j,r,c]=e;if(!c||lv[j]!==lv[i]+1)continue;
    const a=dfs(j,u<c?u:c);if(a){e[2]-=a;G[j][r][2]+=a;return a;}
   }
   return 0n;
  };
  for(;;){const f=dfs(0,1n<<180n);if(!f)break;ans+=f;}
 }
}
const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi,A,B,e,capP,tracked,J=3){
const Y=100000,M=8192,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const frac=(n,d=1n)=>[n,d],add=([n,d],[v,e])=>[n*e+v*d,d*e],
 mul=([n,d],[v,e])=>[n*v,d*e],sub=([n,d],[v,e])=>[n*e-v*d,d*e],
 sc=([n,d],z)=>[n*z,d];
const acc=(p,mode)=>[125n,mode===2?A:B]; // 1 / surviving axis mass
const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=>{
 if(mode===0)return frac(1n);
 const v=frac(2n**BigInt(m));
 if(mode===3)return v;
 if(mode===1)return shifted(p,2n,m);
 const [d,e]=acc(p,mode),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p,mode);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};


const R=tracked.map(x=>x[1]),radix=[];let S=1;
for(const r of R){radix.push(S);S*=r;}
const elig=[];
for(let i=0;i<S;i++){
 let v=[0];for(let z=0;z<R.length;z++){
  const j=Math.floor(i/radix[z])%R[z];if(j)v=Array.from({length:j+1},(_,k)=>v.map(x=>x+k*radix[z])).flat();
 }elig.push(v);
}
const other=e?6n:7n;
let V=[[[7n*(A-B),3,1],[other*(A-B),3,0]],[[BigInt(e?14:13)*B,4,0]]].map(m=>{
 const Q=new Map();for(const [z,a,b] of m)for(let i=0;i<=E;i++)for(let j=0;j<=E;j++){
  const [n,d]=mul(prob(a,5n,i),prob(b,7n,j)),w=z*n*W/d;if(!w)continue;
  const key=S*(i+1)*(j+1);Q.set(key,(Q.get(key)??0n)+w);
 }return Q;
});
let total=0n;const by=[];
for(const pp of primes.filter(p=>p>=11&&p<=capP)){
 const p=BigInt(pp),s=p-1n,h=BigInt(table[pp]??(pp<1000?lo:hi)),c=1000n-h;
 const ntype=tracked.filter(([r])=>r<pp).length, nc=ntype===R.length?S:radix[ntype];
 const G=Array.from({length:2+J*nc},()=>[]);
 const edge=(i,j,cap)=>{const ri=G[i].length,rj=G[j].length;G[i].push([j,rj,cap]);G[j].push([i,ri,0n]);};
 const rate=Array.from({length:J},(_,i)=>1000n*s*p**BigInt(J-1-i)),unit=rate.reduce((a,b)=>a+b,0n);
 for(let side=0;side<2;side++){
  const linear=Array(J*nc).fill(0n),comb=new Map();
  for(const [key,w] of V[side]){
   if(w<10n**13n)continue;
   const mask=key%S,z=BigInt(Math.floor(key/S)),v=1000n*z-h*s;
   if(v<=0n)continue;
   const t=v*p**BigInt(J), full=BigInt(elig[mask].length)*unit;
   if(t>=full){
    for(const mm of elig[mask])for(let j=0;j<J;j++)linear[J*mm+j]+=w*rate[j];
   }else{
    const ky=String(mask)+","+String(t);comb.set(ky,(comb.get(ky)??0n)+w);
   }
  }
  for(let j=0;j<linear.length;j++)if(linear[j]){if(side===0)edge(2+j,1,linear[j]);else edge(0,2+j,linear[j]);}
  for(const [key,w] of comb){
   const [bs,ts]=key.split(","),mask=Number(bs),t=BigInt(ts),id=G.length;G.push([]);
   if(side===0)edge(id,1,w*t);else edge(0,id,w*t);
   for(const mm of elig[mask])for(let j=0;j<J;j++){
    if(side===0)edge(2+J*mm+j,id,w*rate[j]);else edge(id,2+J*mm+j,w*rate[j]);
   }
  }
 }
 const raw=maxflow(G),saving=raw/(6125n*c*s*p**BigInt(J));total+=saving;
 by.push([pp,String(saving),String(total),G.length]);
 if(pp===capP)break;
 const den=c*p**BigInt(E+1),wgt=[(c*p-1000n)*p**BigInt(E)];
 for(let j=1;j<=E;j++)wgt.push(1000n*s*p**BigInt(E-j));
 const idx=tracked.findIndex(([r])=>r===pp);
 const floorWeight=den*10n**11n;
 V=V.map(K=>{
  const N=new Map();for(const [k,w] of K)for(let j=0;j<=8&&Math.floor(k/S)*(j+1)<=M;j++){
   const q=S*Math.floor(k/S)*(j+1)+((k%S)+(idx>=0?Math.min(j,R[idx]-1)*radix[idx]:0));
   N.set(q,(N.get(q)??0n)+w*wgt[j]);
  }
  return new Map([...N].filter(([,w])=>w>=floorWeight).map(([k,w])=>[k,w/den]));
 });
}
return {total,by};}
return {replay,table};})();
const {F,S,lt,smooth,m0}=Grid, W=10n**24n;
const tailEnd=1000000,comp=new Uint8Array(tailEnd+1),late=[];
let count=0;
for(let p=2;p<=tailEnd;p++)if(!comp[p]){
 count++;if(p>100000)late.push(p);
 if(p*p<=tailEnd)for(let q=p*p;q<=tailEnd;q+=p)comp[q]=1;
}
const b=BigInt(count-1);
if(count!==78498||11n**11n>=b*4n**11n)throw Error("prime tail");
const ceil=(n,d)=>(n+d-1n)/d;
function extend(m){
 let T=0n;
 for(const pp of late){
  const p=BigInt(pp),s=p-1n;
  T+=ceil(4000000000n*m,27n*550n*450n**2n*s**3n);
  m=ceil(m*(550n*s**3n+1000n*(7n*p*p-2n*p+1n)),550n*s**3n);
 }
 return T+ceil(320n*m,27n*b*b*121n*109n);
}

const A=25n,B=9n,den=6125n;
const mixture=[[7n*A,2,1],[7n*B,0,1],[7n*A,2,0],[13n*B,4,0],[7n*B,0,0]];
const q=Grid.replay(Grid.table,300,345,A,B,125n,mixture);
const t=q.T+extend(q.m3);
const tracked=[[11,3],[13,3],[17,3],[19,2],[23,2],[29,2],[31,2],[37,2]];
const s=Clip.replay(Clip.table,300,345,A,B,false,251,tracked,3).total;
if(q.Href!==593n||t!==886883126307498017538731n||s!==4239484229059700948871n)throw Error("unexpected exact numerators");
const L=smooth(F(q.Href,den),F(27,49),F(34,125),true);
const U=S(F(q.Href*t,den*W),F(s,W));
if(!lt(U,L))throw Error("no strict gap");
const [n,d]=S(L,U);
if(n*100000000n<=6850n*d)throw Error("reported gap not certified");
console.log(String(t),String(s),Number(n)/Number(d));

{

const A=25n,B=9n,den=6125n;
const mix=[[7n*A,2,1],[7n*B,0,1],[6n*A,2,0],[14n*B,4,0],[6n*B,0,0]];
const q=Grid.replay(Grid.table,300,330,A,B,125n,mix);
const t=q.T+extend(q.m3);
const tracked=[[11,3],[13,3],[17,3],[19,2],[23,2],[29,2],[31,2],[37,2]];
const s=Clip.replay(Clip.table,300,330,A,B,true,83,tracked,3).total;
if(q.Href!==568n||t!==921822321891537172835507n||s!==4227390063532299537693n)throw Error("unexpected exact base");
const L=smooth(F(q.Href,den),F(27,49),F(34,125),true);
const U=S(F(q.Href*t,den*W),F(s,W));
for(const m of [175n,245n]){
 const [n,d]=S(L,S(U,F(1n,m)));
 if(n<=0n)throw Error("not forced");
 console.log(String(m),String(t),String(s),Number(n)/Number(d));
}

const J=S(S(S(L,U),F(-1n,175n)),F(-1n,245n));
if(!lt(F(615,100000),J))throw Error("joint lower floor");
console.log("joint",Number(J[0])/Number(J[1]));
}
~~~
