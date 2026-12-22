// Gauss: exact mixed-rank neighbor code, node standalone.
const RT={"blocks":[{"mask":3,"deck":1,"d":2,"B":[[0,0],[1,12]],"M":[[1,12],[0,0]]},{"mask":5,"deck":1,"d":2,"B":[[0,0],[1,20]],"M":[[1,20],[0,0]]},{"mask":6,"deck":1,"d":2,"B":[[0,0],[1,36]],"M":[[1,36],[0,0]]},{"mask":7,"deck":0,"d":2,"B":[[24,13],[12,41]],"M":[[12,41],[24,13]]},{"mask":7,"deck":1,"d":2,"B":[[48,36],[37,41]],"M":[[37,41],[48,36]]},{"mask":9,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":10,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":11,"deck":0,"d":2,"B":[[8,13],[12,9]],"M":[[12,9],[8,13]]},{"mask":11,"deck":1,"d":2,"B":[[0,4],[5,10]],"M":[[5,10],[0,4]]},{"mask":12,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":13,"deck":0,"d":2,"B":[[16,21],[20,17]],"M":[[20,17],[16,21]]},{"mask":13,"deck":1,"d":2,"B":[[0,4],[5,18]],"M":[[5,18],[0,4]]},{"mask":14,"deck":0,"d":2,"B":[[32,37],[36,33]],"M":[[36,33],[32,37]]},{"mask":14,"deck":1,"d":2,"B":[[0,4],[5,34]],"M":[[5,34],[0,4]]},{"mask":15,"deck":0,"d":2,"B":[[24,9],[8,41]],"M":[[8,41],[24,9]]},{"mask":15,"deck":1,"d":4,"B":[[3,0,0,0],[1,28,13,21],[1,12,45,37],[1,20,36,52]],"M":[[1,4,4,4],[3,24,9,17],[3,8,41,33],[3,16,32,48]]}],"rank":23,"projections":[false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false],"diagRank":6,"fullRank":6,"G":["8800977767891805118737","5035970174789873565696","16184135139757494818","1882648759441559842818","47408420551486746148896","60210330001099958723072"],"offsets":[0,4,8,12,16,20,24,28,32,36,40,44,48,52,56,60]},ST=["3234008847","5570179634","9807069480","15104288768","7247872449","11281629828","14237729792","13270778704","12516020224","8553496576"].map(BigInt),UT=["7247757313","5570035714","11274289156","9797894152","13153337360","9672065056","12952010816","11752439936","142606592","478151168","14227080192","15099496448","12348035072","16047415296","11945394176","13967065088","947978240","276955136","8321761280","15980822528","7718567936","14237564928","1019215872","8539602944","12515803136"].map(BigInt),WM=["7247757313","11274289156","13153337360","117441344","7340672","14237729792","15104288768","12573642752","124895232","8553496576","13153338176","11274289792"],LS=[4352,2816,1792,128,64,32];
const hist=(()=>{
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

const WS=bas(Array.from({length:4095},(_,i)=>i+1).filter(i=>bB([...Sb,combB(W,i)]).length===Sb.length));
let pre=Q.map(x=>W.map(y=>F(x,y))),hist={};const SW=bB([...Sb,...W]);
for(let a=1;a<8192;a++){let cols=W.map((_,j)=>pre.reduce((r,v,i)=>r^((a>>i&1)?v[j]:0),0)),r=bas(cols).length,s=WS.length-bas(WS.map(i=>comb(cols,i))).length,lift=Number(bB([...SW,combB(Q,a)]).length===SW.length);
let key=[r,s,lift].join(",");hist[key]=(hist[key]||0)+1}
return {hist,WS};})();
const core=["7247872449","11281629828","13270778704","14237729792","15104288768","12516020224","8553496576"].map(BigInt),X=["11274289792","5570179634","7247757760","8733070653"].map(BigInt);
const gg=(()=>{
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

let lines=[];for(let a=1;a<16;a++)for(let b=a+1;b<16;b++)if((a^b)>b){let x=combB(X,a),y=combB(X,b);if(F(x,y)===0)lines.push([a,b,a^b])}
if(!X.every(x=>core.every(y=>!F(x,y)))||!core.every(x=>core.every(y=>!F(x,y))))throw Error("core");
if(bB([...core,...X]).length!==11)throw Error("dimension");
let flags={};for(let [a,b] of lines){let V=[...core,combB(X,a),combB(X,b)],i=21-bB([...V,...W]).length,j=18-bB([...V,...Sb]).length,k=[i,j].join(",");flags[k]=(flags[k]||0)+1}
return {forms:X.map(x=>X.map(y=>F(x,y))),lines,flags}})();
function G(n,k){if(k<0||k>n)return 0n;let a=1n,b=1n;for(let i=0;i<k;i++){a*=2n**BigInt(n-i)-1n;b*=2n**BigInt(k-i)-1n}return a/b}
let shell={};for(let d=1;d<=11;d++){let h={};for(let [key,m] of Object.entries(hist.hist)){let [r,s,l]=key.split(",").map(Number),k=12-r,u=d-1;for(let j=0;j<=Math.min(s,u);j++){if(u-j>k-s)continue;let a=BigInt(m)*G(s,j)*G(k-s,u-j)*2n**BigInt((s-j)*(u-j)),t=2n**BigInt(12-u),p=l?2n**BigInt(7-j):0n;h[j]=(h[j]||0n)+a*(t-p);h[j+1]=(h[j+1]||0n)+a*p}}shell[d]=Object.fromEntries(Object.entries(h).filter(([_,v])=>v).map(([k,v])=>[k,String(v)]))}
if(gg.lines.length!==15||shell[9][8]!=="3"||shell[11][5]!=="140")throw Error("census");
console.log(JSON.stringify({hist:hist.hist,shell,gg},null,2));
