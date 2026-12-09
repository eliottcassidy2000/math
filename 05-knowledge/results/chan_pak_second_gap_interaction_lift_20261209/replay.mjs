// node replay.mjs
const ck=(x,s)=>{if(!x)throw Error(s);},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const edges=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+k+1])).flat();
function out(n,m){
 const O=Array(n).fill(0);
 edges(n).forEach(([i,j],k)=>{if(m>>k&1)O[j]|=1<<i;else O[i]|=1<<j;});
 return O;
}
function strong(O){
 const n=O.length,z=(1<<n)-1;let a=1,b=1;
 for(let k=0;k<n;k++)for(let i=0;i<n;i++){
   if(a>>i&1)a|=O[i];
   if(O[i]&b)b|=1<<i;
 }return a===z&&b===z;
}
function profile(O){
 const n=O.length,tri=[];let f=0;
 function walk(a,v,S,k){
   if(O[v]>>a&1){if(k===3)tri.push(S);if(k===5)f++;}
   if(k<5)for(let w=a+1;w<n;w++)if(!(S>>w&1)&&(O[v]>>w&1))walk(a,w,S|1<<w,k+1);
 }
 for(let a=0;a<n;a++)walk(a,a,1<<a,1);
 let d=0;tri.forEach((x,j)=>{for(let k=0;k<j;k++)if(!(x&tri[k]))d++;});
 return [tri.length,f,d];
}
function pathcount(O){
 const n=O.length,z=(1<<n)-1,T=new Uint32Array((z+1)*n);
 for(let i=0;i<n;i++)T[(1<<i)*n+i]=1;
 for(let S=1;S<=z;S++)for(let i=0;i<n;i++){
   const v=T[S*n+i];if(v)for(let j=0;j<n;j++)if(!(S>>j&1)&&O[i]>>j&1)T[(S|1<<j)*n+j]+=v;
 }
 return T.slice(-n).reduce((x,y)=>x+y,0);
}
function *perms(a=[]){if(a.length===6)yield a;else for(let i=0;i<6;i++)if(!a.includes(i))yield*perms([...a,i]);}
function orbit(m){
 const O=out(6,m), S=new Set(), E=edges(6);
 for(const a of perms()){let v=0;E.forEach(([i,j],k)=>{if(O[a[j]]>>a[i]&1)v|=1<<k;});S.add(v);}
 return S;
}
for(let n=1;n<=5;n++)for(let m=0;m<1<<edges(n).length;m++)ck(pathcount(out(n,m))<=15,"small max");
const a6=new Map();
for(let m=0;m<32768;m++){
 const O=out(6,m);if(!strong(O))continue;
 const [t,f,d]=profile(O),h=1+2*(t+f+2*d);
 ck(h!==21&&h>=15&&pathcount(O)===h,"packing count");
 a6.set(m,{h,t,f,d});
}
const rows={
 0:[20,20,22,20,20,22,20,20],1:[16,11,18,11,21,18,21,16],3:[18,9,18,8,22,14,18,9],
 5:[21,16,18,12,21,18,16,12],7:[21,12,15,7,21,15,12,7],9:[14,14,16,14,14,16,14,14],
 11:[18,14,18,13,18,15,15,11],13:[18,18,18,15,14,15,13,11],15:[20,16,16,11,16,14,11,8],
 21:[21,21,22,21,21,22,21,21],23:[21,16,18,14,21,18,16,14],
 27:[16,16,18,18,18,18,16,16],31:[20,20,18,18,18,18,14,14],63:Array(8).fill(22)
};
const used=[];
for(let a=0;a<64;a++){
 const min=Math.min(...Array.from({length:6},(_,r)=>((a<<r)|(a>>(6-r)))&63));
 if(min!==a)continue;used.push(a);
 for(let b=0;b<8;b++){
   const O=Array(6).fill(0),put=(i,j,x)=>{if(x)O[j]|=1<<i;else O[i]|=1<<j;};
   for(let i=0;i<6;i++){put(i,(i+1)%6,0);put(i,(i+2)%6,a>>i&1);if(i<3)put(i,(i+3)%6,b>>i&1);}
   const [t,f,d]=profile(O);ck(rows[a][b]===t+f+2*d,"hexagon row");
 }
}
ck(eq(used,Object.keys(rows).map(Number)),"necklace coverage");
for(const [h,ms] of [[15,[18,22]],[17,[16,83]],[19,[20,26]]]){
 const S=new Set(ms.flatMap(m=>[...orbit(m)]));
 ck(S.size===1440&&[...a6].filter(([k,z])=>z.h===h).every(([k])=>S.has(k))&&[...S].every(k=>a6.get(k).h===h),"orbit coverage");
}
const dst=new Set();
for(const [m,z] of a6)if(z.h===19){
 const aa=Array.from({length:15},(_,i)=>m^(1<<i)).filter(v=>a6.get(v)?.h===23);
 const pp=aa.filter(v=>a6.get(v).d===1);
 ck(aa.length===3&&pp.length===1,"adjacency");dst.add(pp[0]);
}
ck(dst.size===1440&&[...a6].filter(([k,z])=>z.h===23&&z.d===1).every(([k])=>dst.has(k)),"paired bijection");
ck(eq(profile(out(6,20)),[5,4,0])&&eq(profile(out(6,84)),[5,4,1]),"marked switch");
for(const [m,best,targets] of [[18,25,[57,61]],[22,25,[32,48]],[16,27,[16,61]],[83,27,[49]]]){
 const P=out(6,m),arg=[];let min=999;
 for(let d=1;d<63;d++){const f=pathcount([...P.map((x,i)=>d>>i&1?x:x|64),d]);if(f<min){min=f;arg.length=0;}if(f===min)arg.push(d);}
 ck(min===best&&eq(arg,targets),"apex cuts");
}
function clone(m,r,s){
 const L=[0,1,2,...Array(r).fill(3),...Array(s).fill(4),5],P=out(6,m);
 return L.map((x,i)=>L.reduce((bits,y,j)=>bits|((x===y?i<j:!!(P[x]>>y&1))?1<<j:0),0));
}
for(let r=1;r<=5;r++)for(let s=1;s<=5;s++){
 const X=2**(r-1),Y=2**(s-1);
 ck(pathcount(clone(20,r,s))===12*X*Y+6*X+2*Y-1,"minus clone");
 ck(pathcount(clone(84,r,s))===16*X*Y+6*X+2*Y-1,"plus clone");
}
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
function word(x,k){let a=[x];while(k--)a.push(x=T(x));return a;}
for(let a=16;a<=60;a++){
 const P=10n*(1n<<BigInt(a))+1n,B=word(3n*P,a-5),C=word(7n*P,a-5);
 ck(B[11]===1n+30n*243n*(1n<<BigInt(a-11))&&C[11]===1n+70n*243n*(1n<<BigInt(a-11)),"11-shot");
 const S=new Set(B);ck(C.every(x=>!S.has(x)),"delayed merging");
}
console.log("hexagon, labeled switch, strong-seven boundary, recursive readers and signed address controls passed");
