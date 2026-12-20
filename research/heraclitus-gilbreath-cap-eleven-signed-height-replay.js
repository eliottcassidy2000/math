#!/usr/bin/env node
"use strict";
// Independent signed-range replay for the cap-eleven equality shape.
// Run with node. Only small known primes are used to prove marked composites.
const z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826];
const split={"aa":[61,67,89,103,107,109,113],"bb":[53,59,71,73,79,83,97,101],"A":49376532514151,"B":1041135803884889,"nb":9953280,"na":19200000,"score":0.004682947904381943};
const M=614889782588491410n,F=523335099538278551n,R=91554683050211033n;
const ps=[];for(let n=2;n<1000;n++)if(ps.every(p=>p*p>n||n%p!==0))ps.push(n);
let prod=1n;for(const p of ps.filter(n=>n<=47)){prod*=BigInt(p);const allowed=Array.from({length:p},(_,a)=>a).filter(a=>z.every(h=>(a+h)%p!==0));if(allowed.length!==1||Number(F%BigInt(p))!==allowed[0])throw Error("local residue");}
if(prod!==M||F+R+1826n!==M)throw Error("CRT");
const word=z.slice(1).map((a,i)=>(a-z[i])/2);
for(let i=1;ps[i]<=139;i++){const pre=ps.slice(i+1,i+4).map((p,j)=>(p-ps[i+j])/2).join(",");if(pre===word.slice(0,3).join(",")||pre===word.slice(-3).reverse().join(","))throw Error("early tape");}
function runSigned(z,split,K){
 const M=614889782588491410n,F=523335099538278551n,R=91554683050211033n,H=1826n;
 if(F+R+H!==M)throw "reflection";
 const {aa,bb,A,B}=split;
 const norm=(x,p)=>{let a=x%p;return a<0?a+p:a;};
 function inv(a,b){const n=b;let x=1n,y=0n;while(b){const q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1n)throw "inverse";return norm(x,n);}
 const primes=[];for(let n=2;n<=2000;n++)if(primes.every(p=>p*p>n||n%p!==0))primes.push(n);
 function allowed(p){const Q=BigInt(p),u=inv(M%Q,Q),v=new Uint8Array(p).fill(1);
  for(const h of z)v[Number(norm(-(F+BigInt(h))*u,Q))]=0;return v;}
 const invAB=inv(BigInt(A)%BigInt(B),BigInt(B));
 function terms(mod,ps,mult,mate){return ps.map(p=>{const Q=BigInt(p),N=BigInt(mod),t=N/Q,u=inv(t%Q,Q),v=allowed(p),L=[];for(let r=0;r<p;r++)if(v[r]){const x=t*(BigInt(r)*u%Q);L.push([Number(x*mult%N),Number(x*invAB%BigInt(mate))]);}return L;});}
 const right=terms(B,bb,invAB,B),left=terms(A,aa,1n,B);
 const arr=new Float64Array(right.reduce((a,r)=>a*r.length,1));let pos=0;
 function fill(i,x){if(i===right.length){arr[pos++]=x;return;}for(const [u] of right[i]){const t=x+u;fill(i+1,t>=B?t-B:t);}}
 fill(0,0);arr.sort();if(pos!==arr.length)throw "arrays";
 const buckets=65536, Bsize=Math.ceil(B/buckets), lookup=new Uint32Array(buckets+2);
 for(let j=0,k=0;j<lookup.length;j++){const b=j*Bsize;while(k<arr.length&&arr[k]<b)k++;lookup[j]=k;}
 function lb(x){if(x<=0)return 0;if(x>=B)return arr.length;const b=Math.floor(x/Bsize);let lo=lookup[b],hi=lookup[b+1];while(lo<hi){const mid=(lo+hi)>>>1;if(arr[mid]<x)lo=mid+1;else hi=mid;}return lo;}
 const rs=primes.filter(p=>p>=127&&p<=139).map(p=>[p,A%p,allowed(p)]);
 const later=primes.filter(p=>p>=149).map(p=>{const S=new Int16Array(p).fill(-1);for(const h of z)S[norm(-h,p)]=h;return [p,S];});
 const Q=Number(K/BigInt(A)), rem=Number(K%BigInt(A)), watch=1000000000000000000000n;
 let candidates=0,leafCount=0,pass=[0,0],prior=[0,0],hist=[{},{}],failed=[],smallest=[null,null],maxrej=[0,0];
 function verify(x,d){
  const w=BigInt(x)+BigInt(A)*BigInt(d);
  const j=w<0n?1:0, lift=j?-1n-w:w, X=F+M*w;pass[j]++;if(lift<=watch)prior[j]++;
  if(smallest[j]===null||lift<smallest[j])smallest[j]=lift;
  for(const [p,V] of later){const h=V[Number(norm(X,BigInt(p)))];if(h<0)continue;
   const mark=j?R+M*lift+H-BigInt(h):X+BigInt(h);if(mark<=BigInt(p)||mark%BigInt(p)!==0n)throw "factor";
   hist[j][p]=(hist[j][p]??0)+1;maxrej[j]=Math.max(maxrej[j],p);return;}
  failed.push([j,String(lift)]);
 }
 function read(x,v){
  leafCount++;const lo=-Q-(x+rem+1>=A?1:0),hi=Q-(x>rem?1:0),l=norm(v+lo,B),h=l+hi-lo;if(hi-lo>=B)throw "window";
  const x0=x%rs[0][0],x1=x%rs[1][0],x2=x%rs[2][0],x3=x%rs[3][0];
  function scan(i0,i1,shift){
   candidates+=i1-i0;
   for(let i=i0;i<i1;i++){const d=arr[i]+shift;
    if(!rs[0][2][norm(x0+rs[0][1]*(d%rs[0][0]),rs[0][0])])continue;
    if(!rs[1][2][norm(x1+rs[1][1]*(d%rs[1][0]),rs[1][0])])continue;
    if(!rs[2][2][norm(x2+rs[2][1]*(d%rs[2][0]),rs[2][0])])continue;
    if(!rs[3][2][norm(x3+rs[3][1]*(d%rs[3][0]),rs[3][0])])continue;
    verify(x,d);
   }
  }
  const i=lb(l), shift=lo-l;if(h<B)scan(i,lb(h+1),shift);else{scan(i,arr.length,shift);scan(0,lb(h-B+1),shift+B);}
 }
 function dfs(i,x,v){if(i===left.length){read(x,v);return;}for(const [a,u] of left[i]){let y=x+a,w=v+u;if(y>=A){y-=A;w-=1;}if(w>=B)w-=B;if(w<0)w+=B;dfs(i+1,y,w);}}
 dfs(0,0,0);
 return {K:String(K),bound:String(R+M*K),leafCount,right:arr.length,candidates,pass,prior,hist,maxrej,smallest:smallest.map(String),failed};
}
const ans=runSigned(z,split,10000000000000000000000n);
const expected={"K":"10000000000000000000000","bound":"6148897825884914100000091554683050211033","leafCount":19200000,"right":9953280,"candidates":74345391,"pass":[257944,257758],"prior":[25759,25918],"hist":[{"149":174931,"151":53704,"157":20444,"163":5753,"167":1814,"173":772,"179":319,"181":131,"191":41,"193":21,"197":6,"199":6,"211":1,"229":1},{"149":174455,"151":54267,"157":20293,"163":5731,"167":1801,"173":710,"179":306,"181":118,"191":49,"193":13,"197":10,"199":2,"211":2,"229":1}],"maxrej":[229,229],"smallest":["10131122812540789","1249866810296685"],"failed":[]};
if(JSON.stringify(ans)!==JSON.stringify(expected))throw Error(JSON.stringify(ans));
console.log(JSON.stringify(ans,null,2));
