// Gauss: exact mixed-rank neighbor code, node standalone.
const RT={"blocks":[{"mask":3,"deck":1,"d":2,"B":[[0,0],[1,12]],"M":[[1,12],[0,0]]},{"mask":5,"deck":1,"d":2,"B":[[0,0],[1,20]],"M":[[1,20],[0,0]]},{"mask":6,"deck":1,"d":2,"B":[[0,0],[1,36]],"M":[[1,36],[0,0]]},{"mask":7,"deck":0,"d":2,"B":[[24,13],[12,41]],"M":[[12,41],[24,13]]},{"mask":7,"deck":1,"d":2,"B":[[48,36],[37,41]],"M":[[37,41],[48,36]]},{"mask":9,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":10,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":11,"deck":0,"d":2,"B":[[8,13],[12,9]],"M":[[12,9],[8,13]]},{"mask":11,"deck":1,"d":2,"B":[[0,4],[5,10]],"M":[[5,10],[0,4]]},{"mask":12,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":13,"deck":0,"d":2,"B":[[16,21],[20,17]],"M":[[20,17],[16,21]]},{"mask":13,"deck":1,"d":2,"B":[[0,4],[5,18]],"M":[[5,18],[0,4]]},{"mask":14,"deck":0,"d":2,"B":[[32,37],[36,33]],"M":[[36,33],[32,37]]},{"mask":14,"deck":1,"d":2,"B":[[0,4],[5,34]],"M":[[5,34],[0,4]]},{"mask":15,"deck":0,"d":2,"B":[[24,9],[8,41]],"M":[[8,41],[24,9]]},{"mask":15,"deck":1,"d":4,"B":[[3,0,0,0],[1,28,13,21],[1,12,45,37],[1,20,36,52]],"M":[[1,4,4,4],[3,24,9,17],[3,8,41,33],[3,16,32,48]]}],"rank":23,"projections":[false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false],"diagRank":6,"fullRank":6,"G":["8800977767891805118737","5035970174789873565696","16184135139757494818","1882648759441559842818","47408420551486746148896","60210330001099958723072"],"offsets":[0,4,8,12,16,20,24,28,32,36,40,44,48,52,56,60]},ST=["3234008847","5570179634","9807069480","15104288768","7247872449","11281629828","14237729792","13270778704","12516020224","8553496576"].map(BigInt),UT=["7247757313","5570035714","11274289156","9797894152","13153337360","9672065056","12952010816","11752439936","142606592","478151168","14227080192","15099496448","12348035072","16047415296","11945394176","13967065088","947978240","276955136","8321761280","15980822528","7718567936","14237564928","1019215872","8539602944","12515803136"].map(BigInt),WM=["7247757313","11274289156","13153337360","117441344","7340672","14237729792","15104288768","12573642752","124895232","8553496576","13153338176","11274289792"],LS=[4352,2816,1792,128,64,32];
const LS=[4352,2816,1792,128,64,32];
const two=(()=>{const R=RT,S=ST,U=UT;let off=[],n=0;for(let b of R.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<R.blocks.length;i++){let b=R.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function bas(v){let P=new Map();for(let x of v){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()].sort((a,b)=>b-a)}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=bas(rows),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function bB(v){let P=new Map();for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()]}
const Sb=bB(S),forms=Array.from({length:11},(_,k)=>Sb.map(s=>U.reduce((a,y,j)=>a|((F(s,y)>>k&1)<<j),0))),E=U.map(x=>U.reduce((a,y,j)=>a|((F(x,y)>>10&1)<<j),0));

const FB=Array.from({length:11},(_,k)=>U.map(x=>U.reduce((a,y,j)=>a|((F(x,y)>>k&1)<<j),0)));
const sf=Array.from({length:512},(_,s)=>Array.from({length:10},(_,k)=>comb(forms[k],s)));
function rk(A,lim=25){let p=new Int32Array(25),r=0;for(let v of A){let x=v;while(x){let j=31-Math.clz32(x);if(p[j])x^=p[j];else{p[j]=x;if(++r>lim)return r;break}}}return r}
let D=new Map(),stats={all:0,dim:0,single:0};for(let a=1;a<512;a++)for(let b=a+1;b<512;b++)if((a^b)>b){stats.all++;let K=nul([...sf[a],...sf[b]],25);if(K.length<10)continue;stats.dim++;let key=K.join(",");if(D.has(key))continue;let M=FB.map(f=>K.map(x=>K.reduce((z,y,j)=>z|(par(comb(f,x)&y)<<j),0))),lim=2*(K.length-10);if(M.some(f=>rk(f,lim)>lim))continue;D.set(key,{K,M,lim});}
stats.single=D.size;let out=[],allHist={};for(let [key,{K,M,lim}] of D){let n=K.length,cur=new Int32Array(n),bad=false,prev=0,maxr=0;for(let i=1;i<2048;i++){let g=i^(i>>1),j=31-Math.clz32(g^prev);prev=g;for(let k=0;k<n;k++)cur[k]^=M[j][k];let r=rk(cur,lim);if(r>lim){bad=true;break}maxr=Math.max(maxr,r)}if(!bad){out.push({K,M,lim,maxr});allHist[n]=(allHist[n]||0)+1}}return {stats,allHist,out};})();
if(two.stats.all!==43435||two.out.length!==817)throw Error("two-cut census");
console.log("two",two.stats,two.allHist);
const carriers=(()=>{
const R=RT,S=ST,U=UT;let off=[],n=0;for(let b of R.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<R.blocks.length;i++){let b=R.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function bas(v){let P=new Map();for(let x of v){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()].sort((a,b)=>b-a)}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=bas(rows),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function bB(v){let P=new Map();for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()]}
const Sb=bB(S),forms=Array.from({length:11},(_,k)=>Sb.map(s=>U.reduce((a,y,j)=>a|((F(s,y)>>k&1)<<j),0))),E=U.map(x=>U.reduce((a,y,j)=>a|((F(x,y)>>10&1)<<j),0));

const W=WM.map(BigInt),BB=bB(W);if(BB.length!==12||W.some(x=>W.some(y=>F(x,y))))throw Error("W");
let pivot=new Map();function insert(x){while(x){let j=x.toString(2).length;if(pivot.has(j))x^=pivot.get(j);else{pivot.set(j,x);return true}}return false}
W.forEach(insert);let Q=U.filter(insert);if(Q.length!==13)throw Error("quotient");

const PP=bB([...W,...LS.map(a=>combB(Q,a))]);let info=[],hist={};
for(let {K,M,lim,maxr} of two.out){let A=K.map(x=>combB(U,x)),D=nul(M.flat(),K.length),Dr=D.map(x=>combB(A,x));if(bB([...PP,...A]).length===PP.length)continue;let dout=bB([...PP,...Dr]).length-PP.length,d=K.length-D.length;let key=[K.length,D.length,dout].join(",");hist[key]=(hist[key]||0)+1;info.push({K,M,D,d,dout,maxr,lim});}
return {hist,info};})();
const tight=(()=>{const DD=carriers.info;const R=RT,S=ST,U=UT;let off=[],n=0;for(let b of R.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<R.blocks.length;i++){let b=R.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function bas(v){let P=new Map();for(let x of v){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()].sort((a,b)=>b-a)}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=bas(rows),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function bB(v){let P=new Map();for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()]}
const Sb=bB(S),forms=Array.from({length:11},(_,k)=>Sb.map(s=>U.reduce((a,y,j)=>a|((F(s,y)>>k&1)<<j),0))),E=U.map(x=>U.reduce((a,y,j)=>a|((F(x,y)>>10&1)<<j),0));

let hist={},out=[];for(let a of DD.filter(x=>x.dout)){let {M,K,maxr}=a,n=K.length,cur=new Int32Array(n),prev=0,rad=[],reason="survives";for(let i=1;i<2048;i++){let g=i^(i>>1),j=31-Math.clz32(g^prev);prev=g;for(let k=0;k<n;k++)cur[k]^=M[j][k];let r=bas(cur).length;if(r!==maxr)continue;rad=bas([...rad,...nul(cur,n)]);if(rad.length>10){reason="radical union >10";break}
if(rad.some(x=>rad.some(y=>M.some(m=>par(comb(m,x)&y))))){reason="nonisotropic radical union";break}}
if(reason==="survives"){let A=nul(M.flatMap(m=>rad.map(x=>comb(m,x))),n);if(A.length<10)reason="joint annihilator <10";else out.push({a,rad,A})}hist[reason]=(hist[reason]||0)+1}
return {hist,out};})();
if(tight.out.length||tight.hist["nonisotropic radical union"]!==428) throw Error("outside radical");
console.log("tight",tight.hist);
const small=(()=>{const DD=carriers.info,MAXN=17;
const R=RT,S=ST,U=UT;let off=[],n=0;for(let b of R.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<R.blocks.length;i++){let b=R.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function bas(v){let P=new Map();for(let x of v){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()].sort((a,b)=>b-a)}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=bas(rows),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function bB(v){let P=new Map();for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()]}
const Sb=bB(S),forms=Array.from({length:11},(_,k)=>Sb.map(s=>U.reduce((a,y,j)=>a|((F(s,y)>>k&1)<<j),0))),E=U.map(x=>U.reduce((a,y,j)=>a|((F(x,y)>>10&1)<<j),0));

const W=WM.map(BigInt),BB=bB(W);if(BB.length!==12||W.some(x=>W.some(y=>F(x,y))))throw Error("W");
let pivot=new Map();function insert(x){while(x){let j=x.toString(2).length;if(pivot.has(j))x^=pivot.get(j);else{pivot.set(j,x);return true}}return false}
W.forEach(insert);let Q=U.filter(insert);if(Q.length!==13)throw Error("quotient");

let PB=new Map();function ins(p,x){while(x){let j=x.toString(2).length; if(p.has(j))x^=p.get(j);else{p.set(j,x);return true}}return false}
function redB(p,x){for(let j=34;j>=1;j--)if((x>>BigInt(j-1)&1n)&&p.has(j))x^=p.get(j);return x}
[...W,...LS.map(a=>combB(Q,a))].forEach(x=>ins(PB,x));
function rank0(v,n,limit=n){let p=new Int32Array(n),r=0;for(let x of v)while(x){let j=31-Math.clz32(x);if(p[j])x^=p[j];else{p[j]=x;if(++r>limit)return r;break}}return r}
function canon(v){let b=bas(v);for(let i=b.length-1;i>=0;i--)for(let j=i-1;j>=0;j--)if(b[j]&(1<<(31-Math.clz32(b[i]))))b[j]^=b[i];return b}
function restrict(m,C){return C.map(x=>{let u=comb(m,x);return C.reduce((z,y,j)=>z|(par(u&y)<<j),0)})}
let stats={carriers:0,reps:0,dim:0,uniq:0,single:0,comb:0},out=[],hist={};
for(let a of DD){let {K,M,D,dout}=a,n=K.length;if(dout||n>MAXN)continue;stats.carriers++;let A=K.map(x=>combB(U,x)),B=D.slice(),X=[];for(let i=0;i<n;i++){let x=1<<i;if(bas([...B,x]).length>B.length){B=bas([...B,x]);X.push(x)}}
let mr=X.map(x=>M.map(m=>comb(m,x))),xm=X.map(x=>redB(PB,combB(A,x))),rows=new Int32Array(11),p=0n,old=0,seen=new Set();
for(let i=1;i<(1<<X.length);i++){let g=i^(i>>1),j=31-Math.clz32(g^old);old=g;p^=xm[j];for(let k=0;k<11;k++)rows[k]^=mr[j][k];if(!p)continue;stats.reps++;if(rank0(rows,n,n-10)>n-10)continue;stats.dim++;let row=canon(rows),key=row.join(",");if(seen.has(key))continue;seen.add(key);stats.uniq++;
let C=nul(row,n),lim=2*(C.length-10),CM=[];let ok=true;for(let m of M){let v=restrict(m,C);if(rank0(v,C.length,lim)>lim){ok=false;break}CM.push(v)}if(!ok)continue;stats.single++;let cur=new Int32Array(C.length),pr=0;for(let t=1;t<2048;t++){let v=t^(t>>1),j=31-Math.clz32(v^pr);pr=v;for(let k=0;k<C.length;k++)cur[k]^=CM[j][k];if(rank0(cur,C.length,lim)>lim){ok=false;break}}if(!ok)continue;stats.comb++;let outC=C.map(x=>combB(A,x).toString());out.push({n,C:outC,lim,row,x:combB(A,comb(X,g)).toString()});}
hist[n]=(hist[n]||0)+1;
}return {stats,out,hist};})();
if(small.out.length!==54||small.stats.reps!==5131008)throw Error("small escape");
console.log("small",small.stats);
const ss=(()=>{const R=RT,S=ST,U=UT;let off=[],n=0;for(let b of R.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<R.blocks.length;i++){let b=R.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function bas(v){let P=new Map();for(let x of v){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()].sort((a,b)=>b-a)}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=bas(rows),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function bB(v){let P=new Map();for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()]}
const Sb=bB(S),forms=Array.from({length:11},(_,k)=>Sb.map(s=>U.reduce((a,y,j)=>a|((F(s,y)>>k&1)<<j),0))),E=U.map(x=>U.reduce((a,y,j)=>a|((F(x,y)>>10&1)<<j),0));

let info=[],seen=new Set,hist={};for(let z of small.out){let A=bB(z.C.map(BigInt)),key=A.map(String).sort().join(",");if(seen.has(key))continue;seen.add(key);let n=A.length,P=A.map(x=>A.map(y=>F(x,y))),M=Array.from({length:11},(_,k)=>P.map(row=>row.reduce((z,x,j)=>z|((x>>k&1)<<j),0))),cur=new Int32Array(n),prev=0,maxr=0,best=[];for(let i=1;i<2048;i++){let g=i^(i>>1),j=31-Math.clz32(g^prev);prev=g;for(let k=0;k<n;k++)cur[k]^=M[j][k];let r=bas(cur).length;if(r>maxr){maxr=r;best=[Array.from(cur)]}else if(r===maxr)best.push(Array.from(cur))}
let keyh=[n,maxr,n-maxr/2-10].join(",");hist[keyh]=(hist[keyh]||0)+1;info.push({A:A.map(String),M,maxr,best});}return {hist,info};})();
const sf=(()=>{const DD=ss.info;const R=RT,S=ST,U=UT;let off=[],n=0;for(let b of R.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<R.blocks.length;i++){let b=R.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function bas(v){let P=new Map();for(let x of v){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()].sort((a,b)=>b-a)}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=bas(rows),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function bB(v){let P=new Map();for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()]}
const Sb=bB(S),forms=Array.from({length:11},(_,k)=>Sb.map(s=>U.reduce((a,y,j)=>a|((F(s,y)>>k&1)<<j),0))),E=U.map(x=>U.reduce((a,y,j)=>a|((F(x,y)>>10&1)<<j),0));

let hist={},out=[];for(let a of DD){let n=a.A.length,rad=[],reason="survives";for(let m of a.best){rad=bas([...rad,...nul(m,n)]);if(rad.length>10){reason="radical union >10";break}if(rad.some(x=>rad.some(y=>a.M.some(m=>par(comb(m,x)&y))))){reason="nonisotropic radical union";break}}if(reason==="survives"){let C=nul(a.M.flatMap(m=>rad.map(x=>comb(m,x))),n);if(C.length<10)reason="joint annihilator <10";else out.push({a,rad,C})}hist[reason]=(hist[reason]||0)+1}return {hist,out};})();
if(sf.out.length||sf.hist["nonisotropic radical union"]!==54)throw Error("small final");
const big=(()=>{const DD=carriers.info.filter(x=>x.K.length>=18&&!x.dout);
const R=RT,S=ST,U=UT;let off=[],n=0;for(let b of R.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<R.blocks.length;i++){let b=R.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function bas(v){let P=new Map();for(let x of v){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()].sort((a,b)=>b-a)}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=bas(rows),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function bB(v){let P=new Map();for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()]}
const Sb=bB(S),forms=Array.from({length:11},(_,k)=>Sb.map(s=>U.reduce((a,y,j)=>a|((F(s,y)>>k&1)<<j),0))),E=U.map(x=>U.reduce((a,y,j)=>a|((F(x,y)>>10&1)<<j),0));

const W=WM.map(BigInt),BB=bB(W);if(BB.length!==12||W.some(x=>W.some(y=>F(x,y))))throw Error("W");
let pivot=new Map();function insert(x){while(x){let j=x.toString(2).length;if(pivot.has(j))x^=pivot.get(j);else{pivot.set(j,x);return true}}return false}
W.forEach(insert);let Q=U.filter(insert);if(Q.length!==13)throw Error("quotient");

const PP=bB([...W,...LS.map(a=>combB(Q,a))]);let stats={carriers:0,cuts:0,outside:0,dim:0,single:0,comb:0},out=[],hist={};
function co(m,C){return C.map(x=>{let u=comb(m,x);return C.reduce((z,y,j)=>z|(par(u&y)<<j),0)})}
function subspaces(n,d,fn){function gen(p,i,s){if(i<d){for(let j=s;j<=n-(d-i);j++)gen([...p,j],i+1,j+1);return}let v=p.map(j=>1<<j),fr=[];for(let k=0;k<d;k++)for(let j=p[k]+1;j<n;j++)if(!p.includes(j))fr.push([k,j]);function walk(q){if(q===fr.length){fn(v);return}let [k,j]=fr[q];walk(q+1);v[k]^=1<<j;walk(q+1);v[k]^=1<<j}walk(0)}gen([],0,0)}
for(let a of DD){let {K,M,D,maxr}=a,n=K.length,A=K.map(x=>combB(U,x)),cur=new Int32Array(n),prev=0,rad=null;stats.carriers++;for(let i=1;i<2048;i++){let g=i^(i>>1),j=31-Math.clz32(g^prev);prev=g;for(let k=0;k<n;k++)cur[k]^=M[j][k];if(bas(cur).length===maxr){rad=nul(cur,n);break}}if(!rad)throw Error("rad");
let Qr=[],bD=bas(D);for(let x of rad)if(bas([...bD,x]).length>bD.length){bD=bas([...bD,x]);Qr.push(x)}
let need=10-maxr/2-D.length;if(need<0)need=0;
subspaces(Qr.length,need,V=>{stats.cuts++;let cut=[...D,...V.map(x=>comb(Qr,x))],C=nul(M.flatMap(m=>cut.map(x=>comb(m,x))),n);if(C.length<10)return;stats.dim++;if(bB([...PP,...C.map(x=>combB(A,x))]).length===PP.length)return;stats.outside++;let lim=2*(C.length-10),CM=M.map(m=>co(m,C));if(CM.some(m=>bas(m).length>lim))return;stats.single++;let cv=new Int32Array(C.length),pv=0,mr=0;for(let i=1;i<2048;i++){let g=i^(i>>1),j=31-Math.clz32(g^pv);pv=g;for(let k=0;k<C.length;k++)cv[k]^=CM[j][k];let r=bas(cv).length;if(r>lim)return;mr=Math.max(mr,r)}stats.comb++;out.push({A:C.map(x=>combB(A,x).toString()),M:CM,maxr:mr,cut:cut.map(x=>combB(A,x).toString())});let key=[n,C.length,lim-mr].join(",");hist[key]=(hist[key]||0)+1;});
}return {stats,hist,out};})();
if(big.out.length!==580)throw Error("big cuts");
console.log("big cuts",big.stats);
const rec=(()=>{const DD=big.out;
const R=RT,S=ST,U=UT;let off=[],n=0;for(let b of R.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<R.blocks.length;i++){let b=R.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function bas(v){let P=new Map();for(let x of v){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()].sort((a,b)=>b-a)}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=bas(rows),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function bB(v){let P=new Map();for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()]}
const Sb=bB(S),forms=Array.from({length:11},(_,k)=>Sb.map(s=>U.reduce((a,y,j)=>a|((F(s,y)>>k&1)<<j),0))),E=U.map(x=>U.reduce((a,y,j)=>a|((F(x,y)>>10&1)<<j),0));

const W=WM.map(BigInt),BB=bB(W);if(BB.length!==12||W.some(x=>W.some(y=>F(x,y))))throw Error("W");
let pivot=new Map();function insert(x){while(x){let j=x.toString(2).length;if(pivot.has(j))x^=pivot.get(j);else{pivot.set(j,x);return true}}return false}
W.forEach(insert);let Q=U.filter(insert);if(Q.length!==13)throw Error("quotient");

const PP=bB([...W,...LS.map(a=>combB(Q,a))]);let seen=new Set(),stats={nodes:0,inside:0,dim:0,radical:0,rank:0,cut:0,esc:0,leaf:0},found=[],hist={};
function G(n,k){if(k<0||k>n)return Infinity;let a=1,b=1;for(let i=0;i<k;i++){a*=2**(n-i)-1;b*=2**(k-i)-1}return Math.round(a/b)}
function co(m,C){return C.map(x=>{let u=comb(m,x);return C.reduce((z,y,j)=>z|(par(u&y)<<j),0)})}
function subspaces(n,d,fn){function gen(p,i,s){if(i<d){for(let j=s;j<=n-(d-i);j++)gen([...p,j],i+1,j+1);return}let v=p.map(j=>1<<j),fr=[];for(let k=0;k<d;k++)for(let j=p[k]+1;j<n;j++)if(!p.includes(j))fr.push([k,j]);function walk(q){if(q===fr.length){fn(v);return}let [k,j]=fr[q];walk(q+1);v[k]^=1<<j;walk(q+1);v[k]^=1<<j}walk(0)}gen([],0,0)}
function canonical(A){let p=bB(A).sort((a,b)=>a>b?-1:1);for(let i=p.length-1;i>=0;i--)for(let j=i-1;j>=0;j--)if(p[j]>>BigInt(p[i].toString(2).length-1)&1n)p[j]^=p[i];return p}
function search(A,M){let n=A.length;if(n<10){stats.dim++;return}if(bB([...PP,...A]).length===PP.length){stats.inside++;return}
let key=canonical(A).map(String).join(",");if(seen.has(key))return;seen.add(key);stats.nodes++;
let D=nul(M.flat(),n),dim=D.length,DR=D.map(x=>combB(A,x)),dout=bB([...PP,...DR]).length-PP.length;
if(dim>=10){if(dim===10&&dout){stats.leaf++;found.push({A:DR.map(String),why:"radical"})}else stats.radical++;return}
let cur=new Int32Array(n),prev=0,best=Infinity,rad=null,need=0,lim=2*(n-10);
for(let i=1;i<2048;i++){let g=i^(i>>1),j=31-Math.clz32(g^prev);prev=g;for(let k=0;k<n;k++)cur[k]^=M[j][k];let r=bas(cur).length;if(r>lim){stats.rank++;return}if(!r)continue;let q=10-r/2-dim;if(q<=0)continue;let cost=G(n-r-dim,q);if(cost<best){best=cost;rad=nul(cur,n);need=q}}
if(rad){let Qr=[],bD=bas(D);for(let x of rad)if(bas([...bD,x]).length>bD.length){bD=bas([...bD,x]);Qr.push(x)}stats.cut++;hist[n]=(hist[n]||0)+1;
subspaces(Qr.length,need,V=>{let cut=[...D,...V.map(x=>comb(Qr,x))],C=nul(M.flatMap(m=>cut.map(x=>comb(m,x))),n);if(C.length>=n)throw Error("no descent");search(C.map(x=>combB(A,x)),M.map(m=>co(m,C)))});return}
let X=[],bD=bas(D);for(let i=0;i<n;i++){let x=1<<i;if(bas([...bD,x]).length>bD.length){bD=bas([...bD,x]);X.push(x)}}
stats.esc++;for(let i=1;i<(1<<X.length);i++){let x=comb(X,i),xx=combB(A,x);if(!dout&&bB([...PP,xx]).length===PP.length)continue;let C=nul(M.map(m=>comb(m,x)),n);if(C.length>=n)throw Error("no escape descent");search(C.map(y=>combB(A,y)),M.map(m=>co(m,C)));}
}
for(let a of DD)search(a.A.map(BigInt),a.M);
return {stats,hist,found};})();
if(rec.found.length||rec.stats.nodes!==636||rec.stats.esc!==0)throw Error("escape");
console.log("closed",rec.stats);
