const RT={"blocks":[{"mask":3,"deck":1,"d":2,"B":[[0,0],[1,12]],"M":[[1,12],[0,0]]},{"mask":5,"deck":1,"d":2,"B":[[0,0],[1,20]],"M":[[1,20],[0,0]]},{"mask":6,"deck":1,"d":2,"B":[[0,0],[1,36]],"M":[[1,36],[0,0]]},{"mask":7,"deck":0,"d":2,"B":[[24,13],[12,41]],"M":[[12,41],[24,13]]},{"mask":7,"deck":1,"d":2,"B":[[48,36],[37,41]],"M":[[37,41],[48,36]]},{"mask":9,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":10,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":11,"deck":0,"d":2,"B":[[8,13],[12,9]],"M":[[12,9],[8,13]]},{"mask":11,"deck":1,"d":2,"B":[[0,4],[5,10]],"M":[[5,10],[0,4]]},{"mask":12,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":13,"deck":0,"d":2,"B":[[16,21],[20,17]],"M":[[20,17],[16,21]]},{"mask":13,"deck":1,"d":2,"B":[[0,4],[5,18]],"M":[[5,18],[0,4]]},{"mask":14,"deck":0,"d":2,"B":[[32,37],[36,33]],"M":[[36,33],[32,37]]},{"mask":14,"deck":1,"d":2,"B":[[0,4],[5,34]],"M":[[5,34],[0,4]]},{"mask":15,"deck":0,"d":2,"B":[[24,9],[8,41]],"M":[[8,41],[24,9]]},{"mask":15,"deck":1,"d":4,"B":[[3,0,0,0],[1,28,13,21],[1,12,45,37],[1,20,36,52]],"M":[[1,4,4,4],[3,24,9,17],[3,8,41,33],[3,16,32,48]]}]},ST=["3234008847","5570179634","9807069480","15104288768","7247872449","11281629828","14237729792","13270778704","12516020224","8553496576"].map(BigInt),UT=["7247757313","5570035714","11274289156","9797894152","13153337360","9672065056","12952010816","11752439936","142606592","478151168","14227080192","15099496448","12348035072","16047415296","11945394176","13967065088","947978240","276955136","8321761280","15980822528","7718567936","14237564928","1019215872","8539602944","12515803136"].map(BigInt);
let off=[],n=0;for(let b of RT.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<RT.blocks.length;i++){let b=RT.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function bases(v){let P=new Map();for(let x of v){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return P}
function red(x,P){while(x){let j=31-Math.clz32(x);if(P.has(j))x^=P.get(j);else break}return x}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=[...bases(rows).values()].sort((a,b)=>b-a),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}


function rankBig(v){let P=new Map;for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return P.size}
function g(n,k,call){function rec(p,s){if(p.length<k){for(let i=s;i<=n-k+p.length;i++)rec([...p,i],i+1);return;}let v=p.map(i=>1<<i),f=[];for(let i=0;i<k;i++)for(let j=p[i]+1;j<n;j++)if(!p.includes(j))f.push([i,j]);function w(t){if(t===f.length){call(v);return}let [i,j]=f[t];w(t+1);v[i]^=1<<j;w(t+1);v[i]^=1<<j}w(0)}rec([],0)}
if(rankBig(ST.slice(0,9))!==9||rankBig(ST)!==9||rankBig(UT)!==25||!ST.every(x=>ST.every(y=>F(x,y)===0)))throw Error('carrier');
const left=Array.from({length:11},(_,k)=>ST.map(x=>UT.reduce((a,y,j)=>a|((F(x,y)>>k&1)<<j),0))),right=Array.from({length:11},(_,k)=>ST.map(x=>UT.reduce((a,y,j)=>a|((F(y,x)>>k&1)<<j),0)));const tables=[...left,...right].map(f=>Int32Array.from({length:512},(_,x)=>comb(f,x)));
function census(k){const hist={},uniq=new Map;let cnt=0,P=new Int32Array(25);g(9,k,V=>{cnt++;P.fill(0);let rank=0;outer:for(let tab of tables)for(let x of V){let y=tab[x];while(y){let j=31-Math.clz32(y);if(P[j])y^=P[j];else{P[j]=y;if(++rank>14)break outer;break}}}hist[rank]=(hist[rank]||0)+1;if(rank<=14){let A=nul([...P].filter(Boolean),25).map(x=>combB(UT,x)),key=A.map(String).join(',');if(!uniq.has(key))uniq.set(key,{A,T:[]});uniq.get(key).T.push(V.map(x=>combB(ST,x)))}});return {cnt,hist,uniq:[...uniq.values()]}}
const six=census(6),seven=census(7),five=census(5);
const top=[21,449,644,114689,7340036,10915845,117440517,168199173,1074009088,2469980165,4885899268,9449302017].map(BigInt);
if(seven.uniq.length!==1||seven.uniq[0].T.length!==1||seven.uniq[0].A.length!==14)throw Error('seven');
let {A,T:[T]}=seven.uniq[0];
if(rankBig([...top,...T])!==12||!T.every(t=>A.every(x=>F(t,x)===0&&F(x,t)===0)))throw Error('T');
let large=six.uniq.filter(x=>x.A.length===14),small=six.uniq.filter(x=>x.A.length===11);
if(large.length!==1||large[0].A.map(String).join(',')!==A.map(String).join(',')||large[0].T.length!==127||!large[0].T.every(t=>rankBig([...t,...T])===7)||small.length!==78||small.some(x=>x.A.every(a=>x.A.every(b=>F(a,b)===0))))throw Error('six');
let V=[...T],Q=[];for(let x of A)if(rankBig([...V,x])>V.length){Q.push(x);V.push(x)}
let all=0,passed=0;g(Q.length,4,v=>{all++;let W=[...T,...v.map(x=>combB(Q,x))];if(W.every(x=>W.every(y=>F(x,y)===0))){passed++;if(rankBig([...top,...W])!==12)throw Error('external seven')}});
if(all!==11811||passed!==31)throw Error('joint rank');
const reduced=[],rankhist={};for(let obj of five.uniq){let A=obj.A,n=A.length,mat=Array.from({length:11},(_,k)=>A.map(x=>A.reduce((s,y,i)=>s|((F(x,y)>>k&1)<<i),0))),C=Array(n).fill(0),max=-1,bestAlt=-1,sel=0,fail=false;for(let i=1;i<2048;i++){let j=31-Math.clz32(i&-i);for(let h=0;h<n;h++)C[h]^=mat[j][h];let rr=bases(C).size;if(rr>2*(n-11)){fail=true;break}max=Math.max(max,rr);if(rr>bestAlt&&C.every((x,i)=>!(x>>i&1)&&C.every((y,j)=>(x>>j&1)===(y>>i&1)))){bestAlt=rr;sel=i^(i>>1)}}let key=fail?'reject '+n:[n,max,bestAlt].join('/');rankhist[key]=(rankhist[key]||0)+1;if(!fail)reduced.push({...obj,max,bestAlt,sel})}
if(reduced.length!==36)throw Error('five filter');
console.log(JSON.stringify({seven:seven.hist,six:six.hist,five:five.hist,rankhist,all,passed}));

{
function canon(v){let P=new Map;for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}let ks=[...P.keys()].sort((a,b)=>a-b);for(let k of ks)for(let j of ks)if(j>k&&(P.get(j)>>BigInt(k-1)&1n))P.set(j,P.get(j)^P.get(k));return ks.map(k=>P.get(k))}
let hist={},seen=new Map,radcuts=0,viable=0,checked=0,passed=0;
for(let obj of reduced.filter(x=>x.A.length===15)){if(obj.T.length!==1)throw Error('one cut');let T=obj.T[0],V=[...T],Q=[];for(let x of obj.A)if(rankBig([...V,x])>V.length){V.push(x);Q.push(x)}if(Q.length!==10)throw Error('quotient');
let n=Q.length,B=Q.map(x=>Q.map(y=>F(x,y))),M=Q.map((x,i)=>B[i].reduce((s,v,j)=>s|(par(v&obj.sel)<<j),0)),rad=nul(M,n),left=Array.from({length:11},(_,k)=>B.map(row=>row.reduce((s,v,i)=>s|((v>>k&1)<<i),0))),right=Array.from({length:11},(_,k)=>B.map((row,i)=>B.reduce((s,v,j)=>s|((v[i]>>k&1)<<j),0))),forms=[...left,...right];if(rad.length!==4)throw Error('rad');
let good=(W)=>W.every(x=>W.every(y=>forms.every(f=>!par(comb(f,x)&y))));
for(let h=0;h<16;h++){radcuts++;let D=h?nul([h],4).map(x=>comb(rad,x)):rad;if(!good(D))continue;let C=nul(forms.flatMap(f=>D.map(x=>comb(f,x))),n);if(C.length<6)continue;viable++;let P=bases(D),Z=[];for(let x of C){let y=red(x,P);if(y){P.set(31-Math.clz32(y),y);Z.push(x)}}if(Z.length!==C.length-D.length)throw Error('basis');g(Z.length,6-D.length,V=>{checked++;let W=[...D,...V.map(x=>comb(Z,x))];if(!good(W))return;passed++;let WW=canon([...T,...W.map(x=>combB(Q,x))]),d=9+11-rankBig([...ST,...WW]),e=12+11-rankBig([...top,...WW]);let k=WW.map(String).join(',');if(!seen.has(k)){seen.set(k,WW);hist[d+'/'+e]=(hist[d+'/'+e]||0)+1}})}}
console.log(JSON.stringify({radcuts,viable,checked,passed,hist,distinct:seen.size}));

}
