// Gauss: exact mixed-rank neighbor code, node standalone.
const RT={"blocks":[{"mask":3,"deck":1,"d":2,"B":[[0,0],[1,12]],"M":[[1,12],[0,0]]},{"mask":5,"deck":1,"d":2,"B":[[0,0],[1,20]],"M":[[1,20],[0,0]]},{"mask":6,"deck":1,"d":2,"B":[[0,0],[1,36]],"M":[[1,36],[0,0]]},{"mask":7,"deck":0,"d":2,"B":[[24,13],[12,41]],"M":[[12,41],[24,13]]},{"mask":7,"deck":1,"d":2,"B":[[48,36],[37,41]],"M":[[37,41],[48,36]]},{"mask":9,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":10,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":11,"deck":0,"d":2,"B":[[8,13],[12,9]],"M":[[12,9],[8,13]]},{"mask":11,"deck":1,"d":2,"B":[[0,4],[5,10]],"M":[[5,10],[0,4]]},{"mask":12,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":13,"deck":0,"d":2,"B":[[16,21],[20,17]],"M":[[20,17],[16,21]]},{"mask":13,"deck":1,"d":2,"B":[[0,4],[5,18]],"M":[[5,18],[0,4]]},{"mask":14,"deck":0,"d":2,"B":[[32,37],[36,33]],"M":[[36,33],[32,37]]},{"mask":14,"deck":1,"d":2,"B":[[0,4],[5,34]],"M":[[5,34],[0,4]]},{"mask":15,"deck":0,"d":2,"B":[[24,9],[8,41]],"M":[[8,41],[24,9]]},{"mask":15,"deck":1,"d":4,"B":[[3,0,0,0],[1,28,13,21],[1,12,45,37],[1,20,36,52]],"M":[[1,4,4,4],[3,24,9,17],[3,8,41,33],[3,16,32,48]]}],"rank":23,"projections":[false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false],"diagRank":6,"fullRank":6,"G":["8800977767891805118737","5035970174789873565696","16184135139757494818","1882648759441559842818","47408420551486746148896","60210330001099958723072"],"offsets":[0,4,8,12,16,20,24,28,32,36,40,44,48,52,56,60]},ST=["3234008847","5570179634","9807069480","15104288768","7247872449","11281629828","14237729792","13270778704","12516020224","8553496576"].map(BigInt),UT=["7247757313","5570035714","11274289156","9797894152","13153337360","9672065056","12952010816","11752439936","142606592","478151168","14227080192","15099496448","12348035072","16047415296","11945394176","13967065088","947978240","276955136","8321761280","15980822528","7718567936","14237564928","1019215872","8539602944","12515803136"].map(BigInt),WM=["7247757313","11274289156","13153337360","117441344","7340672","14237729792","15104288768","12573642752","124895232","8553496576","13153338176","11274289792"],LS=[4352,2816,1792,128,64,32];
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

const V0=[...W,...Q],T0=V0.map(x=>V0.map(y=>F(x,y))),MM=Array.from({length:11},(_,k)=>T0.map(row=>row.reduce((z,v,j)=>z|((v>>k&1)<<j),0)));
const CACHE=new Map();function fast(x,y){let row=CACHE.get(x);if(!row){row=MM.map(m=>comb(m,x));CACHE.set(x,row)}let t=0;for(let k=0;k<11;k++)t|=par(row[k]&y)<<k;return t}
let rows=Array.from({length:8192},(_,a)=>MM.map(m=>comb(m,a<<12)&4095)),ranks=rows.map(a=>bas(a).length);
function extend(K){let P=bas(K),C=[];for(let j=0;j<12;j++){let x=1<<j;if(bas([...P,x]).length>P.length){P=bas([...P,x]);C.push(x)}}return C}
function gen(n,k,call){function g(Piv,i,start){if(i!==k){for(let p=start;p<=n-(k-i);p++)g([...Piv,p],i+1,p+1);return}let V=Piv.map(p=>1<<p),free=[];for(let j=0;j<k;j++)for(let h=Piv[j]+1;h<n;h++)if(!Piv.includes(h))free.push([j,h]);function walk(q){if(q===free.length){call(V);return}let [j,h]=free[q];walk(q+1);V[j]^=1<<h;walk(q+1);V[j]^=1<<h}walk(0)}g([],0,0)}
function solveAffine(A,N){
 let P=new Map(),mask=(1n<<BigInt(N))-1n;for(let x of A){let rhs=x>>BigInt(N)&1n;x&=mask;while(x){let j=x.toString(2).length-1;if(!P.has(j)){P.set(j,[x,rhs]);break}let [v,b]=P.get(j);x^=v;rhs^=b}if(!x&&rhs)return null}
 let piv=[...P.keys()].sort((a,b)=>a-b),free=Array.from({length:N},(_,i)=>i).filter(i=>!P.has(i)),z=0n;
 function parity(x){let p=0n;while(x){x&=x-1n;p^=1n}return p}
 for(let j of piv){let [v,b]=P.get(j);if(parity(v&z)^b)z^=1n<<BigInt(j)}
 let K=free.map(i=>{let x=1n<<BigInt(i);for(let j of piv)if(parity(P.get(j)[0]&x))x^=1n<<BigInt(j);return x});return [z,K]
}
function gb(n,k){let a=1n,b=1n;for(let i=0;i<k;i++){a*= (1n<<BigInt(n-i))-1n;b*=(1n<<BigInt(k-i))-1n;}return a/b}
let res={},witness={};function solve(QB){
 let t=QB.length,d=11-t,K=nul(QB.flatMap(a=>rows[a]),12),o=res[t]??={Q:0,systems:0,validQ:0,valid:0,flags:{},nullities:{},kernelDims:{}};o.Q++;o.kernelDims[K.length]=(o.kernelDims[K.length]||0)+1;if(K.length<d)return;
 let C=extend(K),m=C.length,N=t*m,A=[],X=QB.map(a=>a<<12);
 for(let i=0;i<t;i++){let b=fast(X[i],X[i]);for(let k=0;k<11;k++){let z=BigInt(b>>k&1)<<BigInt(N);for(let u=0;u<m;u++)if((fast(X[i],C[u])^fast(C[u],X[i]))>>k&1)z|=1n<<BigInt(i*m+u);if(z)A.push(z)}
 for(let j=0;j<i;j++){let b=fast(X[i],X[j]);for(let k=0;k<11;k++){let z=BigInt(b>>k&1)<<BigInt(N);for(let u=0;u<m;u++){if(fast(C[u],X[j])>>k&1)z|=1n<<BigInt(i*m+u);if(fast(X[i],C[u])>>k&1)z|=1n<<BigInt(j*m+u)}if(z)A.push(z)}}}
 o.systems++;let sol=solveAffine(A,N);if(!sol)return;
 o.validQ++;let [z,B]=sol,nu=B.length+t*(K.length-d);o.nullities[nu]=(o.nullities[nu]||0)+1;let num=Number(gb(K.length,d)*(1n<<BigInt(nu)));o.valid+=num;
 if(num>1000000)throw Error("large "+num);let ncheck=0;gen(K.length,d,VI=>{let I=VI.map(x=>comb(K,x)),D=[];let p=bas(I);for(let x of K)if(bas([...p,x]).length>p.length){p=bas([...p,x]);D.push(x)}for(let h=0;h<2**B.length;h++){let a=z^combB(B,h),Y=X.map((x,i)=>x^comb(C,Number(a>>BigInt(i*m)&((1n<<BigInt(m))-1n))));for(let u=0;u<2**(t*D.length);u++){let V=[...I,...Y.map((x,i)=>x^comb(D,u>>(i*D.length)&((1<<D.length)-1)))];if(V.some(x=>V.some(y=>fast(x,y))))throw Error("bad");let c=11+Sb.length-bB([...V.map(x=>combB(V0,x)),...Sb]).length;o.flags[c]=(o.flags[c]||0)+1;ncheck++}}});if(ncheck!==num)throw Error("count");(witness[t]??=[]).push({QB,K:K.length,nu});
}
function shell(t){let lim=t+1,allow=Array.from({length:8191},(_,i)=>i+1).filter(a=>ranks[a]<=lim),counts={};function grow(B,span,R){let d=B.length;counts[d]=(counts[d]||0)+1;if(d===t){solve(B);return}let mx=span.at(-1);for(let a of allow){if(a<=mx)continue;let rr=bas([...R,...rows[a]]);if(rr.length>lim)continue;let newS=span.map(x=>x^a);if(newS.some(x=>x<a||ranks[x]>lim))continue;grow([...B,a],[...span,...newS].sort((a,b)=>a-b),rr)}}grow([],[0],[]);console.log({t,counts,result:res[t],witness:t>=3?witness[t]:undefined})}
for(let t=1;t<=5;t++)shell(t);
