// Universal weak-seed certificate under 69 additional named-bit omissions.
// Replays a strictly larger fiber than the preservation-minimal 409+square chart.
const M=951221,K=74999,cut=409,guard=883**2,D=120;
const f=new Uint16Array(M+1);for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[],c=[];for(let x=3;x<=M;x+=2){if(!f[x])p.push(x);if((!f[x]||f[x]>cut)&&x!==guard)c.push(x)}
let E=new Int32Array(K+1),L=new Int32Array(K+1);
for(let i=1,j=0;i<=K;i++){do j++;while((c[j]^p[i])&2);E[i]=j}
let j=c.length-1;while((c[j]^p[K])&2)j--;L[K]=j;
for(let i=K-1;i>=0;i--){do j--;while((c[j]^p[i])&2);L[i]=j}
function localPanel(ar,rankList,budget=3000000){
let {c,E,L,label,K,D}=ar,lo=Math.max(1,rankList[0]-D-1),hi=Math.min(K,rankList.at(-1)+D+1),bit=new Map(rankList.map(r=>[r,1])),live=1,states=[],ref=new Uint16Array(121),nref=new Uint16Array(121),scratch=new Uint16Array(121),count=0,peak=0,merges=0,failed=[];
for(let j=E[lo];j<=L[lo];j++)if(((c[j]>>1)&1)===label[lo])states.push({j,m:new Map([["",live]])});
for(let i=lo+1;i<=hi&&live;i++){let len=Math.min(D+1,i-lo),g=(c[E[i]]-c[E[i-1]])/2;nref[0]=g;for(let r=1;r<len;r++)nref[r]=Math.abs(nref[r-1]-ref[r-1]);let next=[];for(let j=E[i];j<=L[i];j++){let mask=((c[j]>>1)&1)===label[i]?live:(bit.get(i)||0)&live;if(mask)next.push({j,mask,m:new Map()})}
let starts=0,ns=0;for(let st of states){while(starts<next.length&&next[starts].j<=st.j)starts++;for(let k=starts;k<next.length;k++){let a=next[k],g=(c[a.j]-c[st.j])/2,am=a.mask&live;if(!am)continue;for(let [key,sm] of st.m){let mask=sm&am&live;if(!mask)continue;count++;let h=g,last=h===nref[0]?0:1;scratch[0]=h;for(let r=1;r<len;r++){if(r-1>=key.length&&h===nref[r-1]){h=nref[len-1];break}h=Math.abs(h-(r-1<key.length?key.charCodeAt(r-1):ref[r-1]));scratch[r]=h;if(h!==nref[r])last=r+1;}
if(len===D+1&&h>1){failed.push({i,apex:h,ranks:rankList});live&=~mask;am&=live;if(!am)break;continue}
let v=last?String.fromCharCode.apply(null,scratch.subarray(0,last)):"",old=a.m.get(v);if(old!==undefined){a.m.set(v,old|mask);merges++}else{a.m.set(v,mask);ns++}
}}}
states=next.filter(a=>a.m.size);peak=Math.max(peak,ns);if(!states.length&&live)throw Error("empty");[ref,nref]=[nref,ref];
if(count>budget)return {lo,hi,count,peak,merges,failed,stopped:i,undecided:(live?rankList:[])}
}
return {lo,hi,count,peak,merges,failed,safe:rankList.filter((g,j)=>live&(1<<j))}}



const priorGroups=[[18379],[19678,19679,19680,19681],[21811,21812],[24152,24153],[24599],[25432,25433,25434,25435,25436,25437,25438,25439,25440,25441,25442,25443,25444,25445],[25624,25625,25654,25655],[26479,26480,26481],[26716,26717,26718],[26899],[28379],[28591],[29245,29246],[29698],[30091,30092,30093,30095,30107],[30297,30298,30299,30300],[30474,30476,30477,30478,30481,30482,30483,30484,30485],[30955,30956,30957,30959,30960,30961,30962,30963,30964],[31121,31122,31123,31124],[31794,31796,31799],[31996,31997,32009,32010,32011],[32822,32823,32824],[33086,33087],[33283,33284,33287],[33425,33427,33429,33468],[33663,33664,33666,33667,33668,33669,33670,33671,33673,33697,33698],[33879,33894,33895,33897,33923],[34107,34108],[34304,34305,34306,34307,34308],[34498],[35136,35137,35139,35140,35153],[35576,35595,35597],[36477],[36843,36895,36897],[37064,37065,37066,37115,37116],[37461,37512,37526,37527,37538,37539],[37964],[38330,38335,38336,38337,38341,38342],[38571,38600,38601,38602],[39175,39176,39177,39178,39179,39180,39181,39182,39183,39184],[39429],[39593,39596,39597,39635,39637,39638],[39793,39795,39818,39819,39820,39822,39869,39870],[40018,40019,40020,40021,40022,40023,40025],[40260],[40639,40641,40642,40643,40645,40646,40647,40649,40652,40653,40690,40691],[41102,41103],[41568],[41717],[41987,41989,41990,41991]];
const forced=[18941,19555,22987,23556,24960,27919,32206,32437,34654,35382,35860,40875,42666,43491,43877,45365,46818,48063,48569,48858,49094,50302,50788,50961,51162,51584,52198,53534,53804,55276,55891,56219,57085,57326,58639,61130,61334,63018,63673,64756,65847,67977,68819,68951,70164,70914,71688,72224,72521,72653,73136,73721];
const newGroups=[[43171],[46553,46554],[47031,47032,47061],[47440,47441,47442],[47911,47912,47913,47914],[48694,48695,48696,48697],[50174,50178],[50589,50590,50646],[53151],[54408],[56941],[60345,60346,60348,60350],[61651,61652],[62265],[62880,62892,62893],[64628],[66331,66333],[69525]];
const label=Int8Array.from(p,x=>(x>>1)&1);
const oldWild=new Set(priorGroups.flat().concat(forced)),added=new Set(newGroups.flat()), baseline=new Set();
for(let i=1;i<=K;i++){for(let j=E[i-1]+1;j<(i===K?c.length:L[i+1]);j++)if(((c[j]>>1)&1)!==label[i]){baseline.add(i);break}}
const oldMask=new Set([...baseline].filter(i=>!oldWild.has(i))),newMask=new Set([...oldMask].filter(i=>!added.has(i)));
function ok(b,msg){if(!b)throw Error(msg)}
ok(baseline.size===18552&&oldMask.size===18298&&newMask.size===18259,"mask");
for(let x of added)ok(oldMask.has(x)&&E[x]===E[x-1]+1&&L[x]===L[x+1]-1,"non-skip");
const all=priorGroups.concat(forced.map(x=>[x]),newGroups).sort((a,b)=>a[0]-b[0]);
for(let i=1;i<all.length;i++)ok(all[i][0]-all[i-1].at(-1)>=122,"separation");
let work=0;for(let g of newGroups){let z=localPanel({c,E,L,label,K,D},g,50000);ok(!z.stopped&&!z.failed.length&&z.safe.length,"local");work+=z.count}
function env(mask){let A=new Int32Array(K+1),Z=new Int32Array(K+1);for(let i=1,j=0;i<=K;i++){do j++;while(mask.has(i)&&((c[j]>>1)&1)!==label[i]);A[i]=j;}let j=c.length;for(let i=K;i>=0;i--){do j--;while(mask.has(i)&&((c[j]>>1)&1)!==label[i]);Z[i]=j;}return [A,Z]}
const [A,Z]=env(oldMask),[X,Y]=env(newMask);for(let i=0;i<=K;i++)ok(A[i]===X[i]&&Z[i]===Y[i],"changed bounds");
function count(mask){let prev=[[0,1n]];for(let i=1;i<=K;i++){let next=[],z=0n,k=0;for(let j=A[i];j<=Z[i];j++)if(!mask.has(i)||((c[j]>>1)&1)===label[i]){while(k<prev.length&&prev[k][0]<j){z+=prev[k][1];k++}if(z)next.push([j,z])}prev=next}return prev.reduce((s,a)=>s+a[1],0n)}
const n=String(count(oldMask)),m=String(count(newMask));ok(n.length===3034&&m.length===3042&&m.startsWith("16447175503507416823"),"count");
console.log({work,old:oldMask.size,new:newMask.size,oldCountDigits:n.length,newCountDigits:m.length,newPrefix:m.slice(0,20),minSeparation:Math.min(...all.slice(1).map((x,i)=>x[0]-all[i].at(-1)))});
