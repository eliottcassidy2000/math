// Gauss: exact mixed-rank neighbor code, node standalone.
const RT={"blocks":[{"mask":3,"deck":1,"d":2,"B":[[0,0],[1,12]],"M":[[1,12],[0,0]]},{"mask":5,"deck":1,"d":2,"B":[[0,0],[1,20]],"M":[[1,20],[0,0]]},{"mask":6,"deck":1,"d":2,"B":[[0,0],[1,36]],"M":[[1,36],[0,0]]},{"mask":7,"deck":0,"d":2,"B":[[24,13],[12,41]],"M":[[12,41],[24,13]]},{"mask":7,"deck":1,"d":2,"B":[[48,36],[37,41]],"M":[[37,41],[48,36]]},{"mask":9,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":10,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":11,"deck":0,"d":2,"B":[[8,13],[12,9]],"M":[[12,9],[8,13]]},{"mask":11,"deck":1,"d":2,"B":[[0,4],[5,10]],"M":[[5,10],[0,4]]},{"mask":12,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":13,"deck":0,"d":2,"B":[[16,21],[20,17]],"M":[[20,17],[16,21]]},{"mask":13,"deck":1,"d":2,"B":[[0,4],[5,18]],"M":[[5,18],[0,4]]},{"mask":14,"deck":0,"d":2,"B":[[32,37],[36,33]],"M":[[36,33],[32,37]]},{"mask":14,"deck":1,"d":2,"B":[[0,4],[5,34]],"M":[[5,34],[0,4]]},{"mask":15,"deck":0,"d":2,"B":[[24,9],[8,41]],"M":[[8,41],[24,9]]},{"mask":15,"deck":1,"d":4,"B":[[3,0,0,0],[1,28,13,21],[1,12,45,37],[1,20,36,52]],"M":[[1,4,4,4],[3,24,9,17],[3,8,41,33],[3,16,32,48]]}],"rank":23,"projections":[false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false],"diagRank":6,"fullRank":6,"G":["8800977767891805118737","5035970174789873565696","16184135139757494818","1882648759441559842818","47408420551486746148896","60210330001099958723072"],"offsets":[0,4,8,12,16,20,24,28,32,36,40,44,48,52,56,60]},ST=["3234008847","5570179634","9807069480","15104288768","7247872449","11281629828","14237729792","13270778704","12516020224","8553496576"].map(BigInt),UT=["7247757313","5570035714","11274289156","9797894152","13153337360","9672065056","12952010816","11752439936","142606592","478151168","14227080192","15099496448","12348035072","16047415296","11945394176","13967065088","947978240","276955136","8321761280","15980822528","7718567936","14237564928","1019215872","8539602944","12515803136"].map(BigInt),WM=["7247757313","11274289156","13153337360","117441344","7340672","14237729792","15104288768","12573642752","124895232","8553496576","13153338176","11274289792"],LS=[4352,2816,1792,128,64,32];
const census=(()=>{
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
let low=[];let pre=Q.map(x=>W.map(y=>F(x,y))),hist={},groups={},examples={};
for(let a=1;a<8192;a++){let cols=W.map((_,j)=>pre.reduce((r,v,i)=>r^((a>>i&1)?v[j]:0),0)),r=bas(cols).length;hist[r]=(hist[r]||0)+1;if(!examples[r])examples[r]={a,x:combB(Q,a).toString(),cols};if(r===2){low.push(a);let ker=nul(Array.from({length:11},(_,k)=>cols.reduce((s,c,j)=>s|((c>>k&1)<<j),0)),12),key=bas(ker).join(",");groups[key]=(groups[key]||0)+1;}}
let B=bas(low),h={},ks=[];for(let a=1;a<(1<<B.length);a++){let x=comb(B,a),cols=W.map((_,j)=>pre.reduce((r,v,i)=>r^((x>>i&1)?v[j]:0),0)),r=bas(cols).length;h[r]=(h[r]||0)+1;ks.push([x,r])};return {hist,low,B,h,ks,groups,Q:Q.map(String)};})();
const klein=(()=>{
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

let L=LS.map(a=>combB(Q,a)),AA=L.map(x=>W.map(y=>F(x,y))),K=nul(AA.flatMap(cols=>Array.from({length:11},(_,j)=>cols.reduce((z,c,i)=>z|((c>>j&1)<<i),0))),12),I=bas(AA.flat()),P=[];
let p0=bas(K);for(let j=0;j<12;j++){let x=1<<j;if(bas([...p0,x]).length>p0.length){p0=bas([...p0,x]);P.push(x)}}
let IV=new Map(Array.from({length:1<<I.length},(_,a)=>[comb(I,a),a]));
let M=AA.map(cols=>P.map(p=>IV.get(comb(cols,p))));if(K.length!==8||I.length!==4||P.length!==4)throw Error("rank");
let ES=[];for(let i=0;i<16;i++){let j=i>>2,k=i&3,vec=[];for(let m of M)for(let a=0;a<4;a++)for(let b=a;b<4;b++)vec.push(a===b?Number(a===j&&(m[a]>>k&1)):Number(a===j&&(m[b]>>k&1))^Number(b===j&&(m[a]>>k&1)));ES.push(vec)}
let rows=ES[0].map((_,i)=>ES.reduce((r,v,j)=>r|(v[i]<<j),0)),N=nul(rows,16),sol=[];for(let a=1;a<1<<N.length;a++){let z=comb(N,a),r=[0,1,2,3].map(i=>(z>>(4*i))&15);if(bas(r).length===4)sol.push(r)}
return {K,I,P,M,N,sol};})();
if(JSON.stringify(census.hist)!==JSON.stringify({"2":35,"4":40,"5":186,"6":702,"7":1524,"8":1984,"9":1464,"10":1680,"11":576}))throw Error("hist");
if(census.B.length!==6 || census.h[2]!==35 || census.h[4]!==28||Object.keys(census.groups).length!==35||klein.sol.length!==1)throw Error("Klein");
const flags=(()=>{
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
let flags={},examples11=[];let pre=Q.map(x=>W.map(y=>F(x,y))),hist={},groups={},examples={};
for(let a=1;a<8192;a++){let cols=W.map((_,j)=>pre.reduce((r,v,i)=>r^((a>>i&1)?v[j]:0),0)),r=bas(cols).length;hist[r]=(hist[r]||0)+1;if(!examples[r])examples[r]={a,x:combB(Q,a).toString(),cols};if(r===2){let ker=nul(Array.from({length:11},(_,k)=>cols.reduce((s,c,j)=>s|((c>>k&1)<<j),0)),12),key=bas(ker).join(",");groups[key]=(groups[key]||0)+1;
 let KK=ker.map(i=>combB(W,i)),pp=bas(ker),C=[];for(let j=0;j<12;j++){let v=1<<j;if(bas([...pp,v]).length>pp.length){pp=bas([...pp,v]);C.push(v)}}
 for(let i=0;i<4;i++){let ww=[...KK,combB(Q,a)^combB(W,comb(C,i))],s=11+Sb.length-bB([...ww,...Sb]).length;flags[s]=(flags[s]||0)+1;examples11.push({a,i,s})}
}}
return {hist,flags,examples11};})();
if(flags.flags[5]!==140||Object.keys(flags.flags).length!==1)throw Error("socle flags");
console.log(JSON.stringify({hist:census.hist,small:census.h,klein,neighbors:140,flags:flags.flags},null,2));
