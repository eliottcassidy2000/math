#!/usr/bin/env node
"use strict";
// Independent signed lift and exact subset-zeta certificate.
const z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826];
const split={"aa":[61,67,89,103,107,109,113],"bb":[53,59,71,73,79,83,97,101],"A":49376532514151,"B":1041135803884889,"nb":9953280,"na":19200000,"score":0.004682947904381943};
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
 const later=primes.filter(p=>p>=149&&p<=251).map(p=>{const S=new Int16Array(p).fill(-1);for(const h of z)S[norm(-h,p)]=h;return [p,S];});
 const Q=Number(K/BigInt(A)), rem=Number(K%BigInt(A)), watch=1000000000000000000000n;
 const counts=[new Uint32Array(1<<later.length),new Uint32Array(1<<later.length)]; const near=[]; let candidates=0,leafCount=0,pass=[0,0],prior=[0,0],hist=[{},{}],failed=[],smallest=[null,null],maxrej=[0,0];
 function verify(x,d){
  const w=BigInt(x)+BigInt(A)*BigInt(d);
  const j=w<0n?1:0, lift=j?-1n-w:w, X=F+M*w;pass[j]++;if(lift<=watch)prior[j]++;
  if(smallest[j]===null||lift<smallest[j])smallest[j]=lift;

  let mask=0,first=0;for(let i=0;i<later.length;i++){const [p,V]=later[i],h=V[Number(norm(X,BigInt(p)))];if(h<0)continue;
   const mark=j?R+M*lift+H-BigInt(h):X+BigInt(h);if(mark<=BigInt(p)||mark%BigInt(p)!==0n)throw "factor";
   mask|=1<<i;if(!first)first=p;
  }
  counts[j][mask]++;if(!(mask&65535)&&near.length<15)near.push([j,String(lift),mask]);if(first){hist[j][first]=(hist[j][first]??0)+1;maxrej[j]=Math.max(maxrej[j],first);}else failed.push([j,String(lift)]);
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
 const histMasks=counts.map(array=>Array.from(array.entries()).filter(([k,v])=>v));return {primeList:later.map(([p])=>p),near,histMasks,K:String(K),bound:String(R+M*K),leafCount,right:arr.length,candidates,pass,prior,hist,maxrej,smallest:smallest.map(String),failed};
}
const minimumBanks=function minimumBanks(out,limit){
 const n=out.primeList.filter(p=>p<=limit).length, size=1<<n, full=size-1;const C=[new Uint32Array(size),new Uint32Array(size),new Uint32Array(size)];
 for(let i=0;i<2;i++)for(const [mask,count] of out.histMasks[i]){C[i][mask&full]+=count;C[2][mask&full]+=count;}
 const pop=new Uint8Array(size);for(let i=1;i<size;i++)pop[i]=pop[i>>1]+(i&1);
 const decode=m=>out.primeList.slice(0,n).filter((p,i)=>m>>i&1);
 return C.map(array=>{if(array[0])return {missing:array[0]};const single=out.primeList.slice(0,n).map((p,i)=>[p,array[1<<i]]).filter(x=>x[1]);for(let i=0;i<n;i++)for(let x=0;x<size;x++)if(x>>i&1)array[x]+=array[x^(1<<i)];let best=n+1,cnt=0,inter=full,uni=0,first=0;for(let m=0;m<size;m++){if(array[full^m]||pop[m]>best)continue;if(pop[m]<best){best=pop[m];cnt=0;inter=full;uni=0;first=m;}cnt++;inter&=m;uni|=m;}return {best,cnt,first:decode(first),mandatory:decode(inter),unused:decode(full^uni),single};});
};
const out=runSigned(z,split,20000000000000000000000n);
const cover={};for(const p of [229,233,239,241,251])cover[p]=minimumBanks(out,p);
const actual={summary:{...out,histMasks:out.histMasks.map(x=>x.length)},cover};
if(JSON.stringify(actual)!==JSON.stringify({"summary":{"primeList":[149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241,251],"near":[[0,"16205697739581191961618",589824],[0,"17075145106560471602921",65536],[1,"16581896278108426373873",917504]],"histMasks":[349828,350292],"K":"20000000000000000000000","bound":"12297795651769828200000091554683050211033","leafCount":19200000,"right":9953280,"candidates":148680517,"pass":[515025,515371],"prior":[25759,25918],"hist":[{"149":349336,"151":107332,"157":40641,"163":11501,"167":3656,"173":1527,"179":608,"181":266,"191":89,"193":37,"197":16,"199":9,"211":4,"229":1,"233":2},{"149":349214,"151":107959,"157":40679,"163":11462,"167":3591,"173":1472,"179":605,"181":233,"191":96,"193":31,"197":17,"199":5,"211":3,"223":2,"229":1,"239":1}],"maxrej":[233,239],"smallest":["10131122812540789","1249866810296685"],"failed":[]},"cover":{"229":[{"missing":2},{"missing":1},{"missing":3}],"233":[{"best":13,"cnt":29,"first":[149,151,157,163,167,173,179,181,191,193,197,199,233],"mandatory":[151,157,173,199,233],"unused":[],"single":[[151,1],[157,1],[173,1],[199,2],[233,2]]},{"missing":1},{"missing":1}],"239":[{"best":13,"cnt":39,"first":[149,151,157,163,167,173,179,181,191,193,197,199,233],"mandatory":[151,157,173,199,233],"unused":[],"single":[[151,1],[157,1],[173,1],[199,2],[233,2]]},{"best":12,"cnt":1,"first":[149,151,157,163,173,179,181,193,199,223,233,239],"mandatory":[149,151,157,163,173,179,181,193,199,223,233,239],"unused":[167,191,197,211,227,229],"single":[[179,1],[199,1],[239,1]]},{"best":14,"cnt":16,"first":[149,151,157,163,167,173,179,181,191,197,199,211,233,239],"mandatory":[151,157,173,179,181,199,233,239],"unused":[],"single":[[151,1],[157,1],[173,1],[179,1],[199,3],[233,2],[239,1]]}],"241":[{"best":13,"cnt":55,"first":[149,151,157,163,167,173,179,181,191,193,197,199,233],"mandatory":[157,199,233],"unused":[],"single":[[199,1],[233,2]]},{"best":12,"cnt":3,"first":[149,151,157,163,173,179,181,193,199,223,233,239],"mandatory":[149,151,157,163,181,199,223],"unused":[211,227],"single":[[199,1]]},{"best":14,"cnt":31,"first":[149,151,157,163,167,173,179,181,191,197,199,211,233,239],"mandatory":[151,199,233],"unused":[],"single":[[199,2],[233,2]]}],"251":[{"best":13,"cnt":84,"first":[149,151,157,163,167,173,179,181,191,193,197,199,233],"mandatory":[157,199,233],"unused":[],"single":[[199,1],[233,1]]},{"best":12,"cnt":3,"first":[149,151,157,163,173,179,181,193,199,223,233,239],"mandatory":[149,151,157,163,181,199,223],"unused":[211,227,251],"single":[[199,1]]},{"best":13,"cnt":2,"first":[149,151,157,163,167,173,179,181,191,193,199,233,251],"mandatory":[149,151,157,163,167,173,179,191,193,199,233,251],"unused":[197,211,223,229,239,241],"single":[[199,2],[233,1]]}]}}))throw Error(JSON.stringify(actual));
console.log(JSON.stringify(actual,null,2));
