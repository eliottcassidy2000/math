// Universal weak-seed certificate under 69 additional named-bit omissions.
// Replays a strictly larger fiber than the preservation-minimal 409+square chart.
const M=951221,K=74999,cut=409,guard=883**2,D=120;
const f=new Uint16Array(M+1);for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[],c=[];for(let x=3;x<=M;x+=2){if(!f[x])p.push(x);if((!f[x]||f[x]>cut)&&x!==guard)c.push(x)}
let E=new Int32Array(K+1),L=new Int32Array(K+1);
for(let i=1,j=0;i<=K;i++){do j++;while((c[j]^p[i])&2);E[i]=j}
let j=c.length-1;while((c[j]^p[K])&2)j--;L[K]=j;
for(let i=K-1;i>=0;i--){do j--;while((c[j]^p[i])&2);L[i]=j}
let eligible=[],all=0;
for(let i=122;i<K;i++){
 const lo=E[i-1]+1,hi=L[i+1]-1;let wrong=false;for(let z=lo;z<=hi;z++)if((c[z]^p[i])&2){wrong=true;break}if(!wrong)continue;all++;
 if(E[i-1]!==L[i-1]||E[i+1]!==L[i+1]||E[i]!==L[i])continue;
 let a=lo;do a++;while((c[a]^p[i+1])&2);let b=hi;do b--;while((c[b]^p[i-1])&2);
 if(a!==E[i+1]||b!==L[i-1])continue;
 eligible.push({i,lo,hi,l:i-121,h:Math.min(K,i+121)});
}
const empty=new Uint16Array(0),scratch=new Uint16Array(121);
function check(t,budget=10000){
 let states=[],count=0,peak=0,merges=0,oldParity=[];
 for(let j=E[t.l];j<=L[t.l];j++)if(!((c[j]^p[t.l])&2))states.push({j,v:empty});
 peak=states.length;
 for(let i=t.l+1;i<=t.h;i++){
  let m=new Map(),next=[],len=Math.min(i-t.l,121),parity=new Uint8Array(len);
  parity[0]=(((p[i]-p[i-1])/2)&1)^+(i===t.i||i===t.i+1);
  for(let k=1;k<len;k++)parity[k]=parity[k-1]^oldParity[k-1];
  const lo=i===t.i?t.lo:E[i],hi=i===t.i?t.hi:L[i];
  for(const st of states)for(let j=Math.max(st.j+1,lo);j<=hi;j++)if(Boolean((c[j]^p[i])&2)===(i===t.i)){
    count++;let u=(c[j]-c[st.j])/2;if(u>65535||(u&1)!==parity[0])throw Error("bad parity");
    scratch[0]=u;let last=u>1?0:-1;
    if(!(st.v.length===0&&u<=1))for(let k=1;k<len;k++){u=Math.abs(u-(k-1<st.v.length?st.v[k-1]:oldParity[k-1]));scratch[k]=u;if(u>1)last=k;if(k>=st.v.length&&u<=1)break}
    if(len===121&&last===120)return {pass:false,i,apex:scratch[120],count,peak};
    const v=last<0?empty:scratch.slice(0,last+1),key=j+"|"+String.fromCharCode(...v);
    if(m.has(key)){merges++;continue}m.set(key,next.length);next.push({j,v});
  }
  if(next.length===0)return {pass:false,empty:true,i,count};
  states=next;oldParity=parity;peak=Math.max(peak,next.length);if(count>budget)return {pass:null,i,count,peak}
 }
 return {pass:true,count,peak,merges}
}

const packed=[18941,19555,22987,23556,24230,24960,27919,29241,30061,30516,30874,31000,31200,32206,32437,32807,33552,34654,35382,35860,36485,37085,37446,38266,39309,39960,40118,40586,40875,42666,43491,43877,45365,46818,48063,48569,48858,49094,50302,50788,50961,51162,51584,52198,53534,53804,55276,55891,56219,57085,57326,58639,61130,61334,63018,63673,64756,65847,67977,68819,68951,70164,70914,71688,72224,72521,72653,73136,73721],S=new Set(packed);
function assert(ok,msg){if(!ok)throw Error(msg)}
let work=0,peak=0;
for(let k=0;k<packed.length;k++){
 const i=packed[k],t=eligible.find(t=>t.i===i);assert(t&&(!k||i-packed[k-1]>=122),"separated local omission");
 const r=check(t,20000);assert(r.pass,"local certificate failed at "+i);work+=r.count;peak=Math.max(peak,r.peak);
 assert(t.hi-t.lo===1,"binary alternate");
}
let A=new Int32Array(K+1),B=new Int32Array(K+1);
for(let i=1,j2=0;i<=K;i++){do j2++;while(!S.has(i)&&((c[j2]^p[i])&2));A[i]=j2}
let j2=c.length-1;while(!S.has(K)&&((c[j2]^p[K])&2))j2--;B[K]=j2;
for(let i=K-1;i>=0;i--){do j2--;while(!S.has(i)&&((c[j2]^p[i])&2));B[i]=j2}
function needed(E,L,i){const lo=E[i-1]+1,hi=i===K?c.length-1:L[i+1]-1;for(let z=lo;z<=hi;z++)if((c[z]^p[i])&2)return true;return false}
let orig=[],keep=[],change=0;for(let i=1;i<=K;i++){assert(S.has(i)||(A[i]===E[i]&&B[i]===L[i]),"envelope");if(A[i]!==E[i]||B[i]!==L[i])change++;if(needed(E,L,i))orig.push(i);if(!S.has(i)&&needed(A,B,i))keep.push(i)}
const origSet=new Set(orig),keepSet=new Set(keep);
assert(!keep.some(i=>!origSet.has(i))&&orig.length===18552&&keep.length===18483&&change===69,"mask");
let E2=new Int32Array(K+1),L2=new Int32Array(K+1);
for(let i=1,k=0;i<=K;i++){do k++;while(keepSet.has(i)&&((c[k]^p[i])&2));E2[i]=k}
let k=c.length-1;while(keepSet.has(K)&&((c[k]^p[K])&2))k--;L2[K]=k;
for(let i=K-1;i>=0;i--){do k--;while(keepSet.has(i)&&((c[k]^p[i])&2));L2[i]=k}
for(let i=0;i<=K;i++)assert(E2[i]===A[i]&&L2[i]===B[i],"compressed envelope");
function count(mask,E,L){let prev=[[0,1n]];for(let i=1;i<=K;i++){let next=[],v=0n,k=0;for(let j=E[i];j<=L[i];j++)if(!mask.has(i)||!((c[j]^p[i])&2)){while(k<prev.length&&prev[k][0]<j){v+=prev[k][1];k++}if(v)next.push([j,v])}prev=next}return prev.reduce((s,a)=>s+a[1],0n)}
let oldN=count(origSet,E,L),newN=count(keepSet,A,B);
assert(newN===oldN*2n**69n,"independent doubling");
console.log({work,peak,baseline:orig.length,retained:keep.length,extraFamilyFactor:String(newN/oldN),oldDigits:String(oldN).length,newDigits:String(newN).length});
