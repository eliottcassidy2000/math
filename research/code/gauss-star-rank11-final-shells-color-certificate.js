// Gauss: exact mixed-rank neighbor code, node standalone.
const RT={"blocks":[{"mask":3,"deck":1,"d":2,"B":[[0,0],[1,12]],"M":[[1,12],[0,0]]},{"mask":5,"deck":1,"d":2,"B":[[0,0],[1,20]],"M":[[1,20],[0,0]]},{"mask":6,"deck":1,"d":2,"B":[[0,0],[1,36]],"M":[[1,36],[0,0]]},{"mask":7,"deck":0,"d":2,"B":[[24,13],[12,41]],"M":[[12,41],[24,13]]},{"mask":7,"deck":1,"d":2,"B":[[48,36],[37,41]],"M":[[37,41],[48,36]]},{"mask":9,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":10,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":11,"deck":0,"d":2,"B":[[8,13],[12,9]],"M":[[12,9],[8,13]]},{"mask":11,"deck":1,"d":2,"B":[[0,4],[5,10]],"M":[[5,10],[0,4]]},{"mask":12,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":13,"deck":0,"d":2,"B":[[16,21],[20,17]],"M":[[20,17],[16,21]]},{"mask":13,"deck":1,"d":2,"B":[[0,4],[5,18]],"M":[[5,18],[0,4]]},{"mask":14,"deck":0,"d":2,"B":[[32,37],[36,33]],"M":[[36,33],[32,37]]},{"mask":14,"deck":1,"d":2,"B":[[0,4],[5,34]],"M":[[5,34],[0,4]]},{"mask":15,"deck":0,"d":2,"B":[[24,9],[8,41]],"M":[[8,41],[24,9]]},{"mask":15,"deck":1,"d":4,"B":[[3,0,0,0],[1,28,13,21],[1,12,45,37],[1,20,36,52]],"M":[[1,4,4,4],[3,24,9,17],[3,8,41,33],[3,16,32,48]]}],"rank":23,"projections":[false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false],"diagRank":6,"fullRank":6,"G":["8800977767891805118737","5035970174789873565696","16184135139757494818","1882648759441559842818","47408420551486746148896","60210330001099958723072"],"offsets":[0,4,8,12,16,20,24,28,32,36,40,44,48,52,56,60]},ST=["3234008847","5570179634","9807069480","15104288768","7247872449","11281629828","14237729792","13270778704","12516020224","8553496576"].map(BigInt),UT=["7247757313","5570035714","11274289156","9797894152","13153337360","9672065056","12952010816","11752439936","142606592","478151168","14227080192","15099496448","12348035072","16047415296","11945394176","13967065088","947978240","276955136","8321761280","15980822528","7718567936","14237564928","1019215872","8539602944","12515803136"].map(BigInt),WM=["7247757313","11274289156","13153337360","117441344","7340672","14237729792","15104288768","12573642752","124895232","8553496576","13153338176","11274289792"],LS=[4352,2816,1792,128,64,32];
const SS=(()=>{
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
let WS=bas(Array.from({length:4095},(_,i)=>i+1).filter(i=>bB([...Sb,combB(W,i)]).length===Sb.length)),A=[];if(WS.length!==7||Sb.length!==9)throw Error("socle");for(let i=1;i<128;i++){let s=combB(W,comb(WS,i)),r=bas(Q.map(x=>F(x,s))).length;if(r<=5)A.push({i,r,s:String(s)})}return A;})();
const cc=(()=>{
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

const pre=Q.map(x=>W.map(y=>F(x,y))),B=Q.map(x=>Q.map(y=>F(x,y))),br=Array.from({length:8192},(_,a)=>Q.map((_,j)=>B.reduce((s,row,i)=>s^((a>>i&1)?row[j]:0),0))),im=Array.from({length:8192},(_,a)=>bas(W.map((_,j)=>pre.reduce((r,v,i)=>r^((a>>i&1)?v[j]:0),0))));
function compat(x,y){let p=new Int16Array(11);for(let v of im[x].concat(im[y]))while(v){let j=31-Math.clz32(v);if(p[j])v^=p[j];else{p[j]=v;break}}let v=comb(br[x],y);while(v){let j=31-Math.clz32(v);if(p[j])v^=p[j];else return false}return true}
let results=[];for(let {i,r,s,best} of SS){if(r>5)continue;s=BigInt(s);let a=nul(Array.from({length:11},(_,j)=>Q.reduce((v,x,k)=>v|((F(x,s)>>j&1)<<k),0)),13),P=Array.from({length:(1<<a.length)-1},(_,j)=>comb(a,j+1)),N=P.length,adj=Array.from({length:N},()=>new Uint8Array(N)),deg=new Uint32Array(N);for(let j=0;j<N;j++)for(let k=0;k<j;k++)if(compat(P[j],P[k])){adj[j][k]=adj[k][j]=1;deg[j]++;deg[k]++}
let order=Array.from({length:N},(_,i)=>i).sort((a,b)=>deg[b]-deg[a]),cl=[],colors=new Int16Array(N).fill(-1);
for(let x of order){let z=0;while(z<cl.length&&cl[z].some(y=>adj[x][y]))z++;if(z===cl.length)cl.push([]);cl[z].push(x);colors[x]=z}
results.push({i,r,size:N,colors:cl.length,maxdegree:Math.max(...deg),maxind:Math.max(...cl.map(a=>a.length))})}
return results;})();
if(cc.length!==16||Math.max(...cc.map(x=>x.colors))!==208)throw Error("color bound");
console.log(JSON.stringify({colorBounds:cc},null,2));
const CAP=8,DEPTH=7;
const ex=(()=>{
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

const pre=Q.map(x=>W.map(y=>F(x,y))),cols=[[]],map=[[]],rank=[0],pool=[],B=Q.map(x=>Q.map(y=>F(x,y)));
for(let a=1;a<8192;a++){cols[a]=W.map((_,j)=>pre.reduce((r,v,i)=>r^((a>>i&1)?v[j]:0),0));map[a]=bas(Array.from({length:11},(_,k)=>cols[a].reduce((s,c,j)=>s|((c>>k&1)<<j),0)));rank[a]=map[a].length;if(rank[a]<=CAP)pool.push(a)}
const br=Array.from({length:8192},(_,a)=>Q.map((_,j)=>B.reduce((s,row,i)=>s^((a>>i&1)?row[j]:0),0)));
const h=Array.from({length:DEPTH+1},()=>({tried:0,good:0,rank:{}})),out=[];
function dfs(bs,r,piv,P,last){let k=bs.length;if(k===DEPTH){out.push({b:bs,r,rank:P.size});return}
for(let x of pool){if(x<(1<<(last+1))||(x&piv))continue;let rr=bas([...r,...map[x]]);if(rr.length>CAP)continue;h[k+1].tried++;
let pp=new Map(P),ok=true;
for(let i=0;i<k&&ok;i++){let rhs=comb(br[x],bs[i]);for(let t=0;t<11;t++){let mask=0n;for(let u=0;u<12;u++){if(cols[bs[i]][u]>>t&1)mask|=1n<<BigInt(k*12+u);if(cols[x][u]>>t&1)mask|=1n<<BigInt(i*12+u)}let y=rhs>>t&1;while(mask){let j=mask.toString(2).length-1;if(pp.has(j)){let a=pp.get(j);mask^=a[0];y^=a[1]}else{pp.set(j,[mask,y]);break}}if(!mask&&y){ok=false;break}}}
if(ok){h[k+1].good++;h[k+1].rank[rr.length]=(h[k+1].rank[rr.length]||0)+1;dfs([...bs,x],rr,piv|(1<<(31-Math.clz32(x))),pp,31-Math.clz32(x))}
}}
dfs([],[],0,new Map,-1);return {h,out,pool:pool.length};
})();
if(ex.out.length||JSON.stringify(ex.h.map(x=>x.good))!==JSON.stringify([0,4471,84473,21681,329,1,0,0]))throw Error("rank-seven replay");
console.log(JSON.stringify({rankSeven:ex.h},null,2));
