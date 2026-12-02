
function canon(R){const n=R.length, d=R.map(x=>x.toString(2).replace(/0/g,"").length),p=Array.from({length:n},(_,i)=>i).sort((a,b)=>d[a]-d[b]);let B=Infinity;
function go(k){if(k===n){let x=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)x=x*2+((R[p[i]]>>p[j])&1);if(x<B)B=x;return}
const t=d[p[k]];for(let i=k;i<n&&d[p[i]]===t;i++){[p[i],p[k]]=[p[k],p[i]];go(k+1);[p[i],p[k]]=[p[k],p[i]];}}
go(0);return B;}
function reps(prev){const n=prev[0].length,C=new Map();for(const R of prev)for(let o=0;o<(1<<n);o++){const S=R.map((r,i)=>r|((((o>>i)&1)^1)<<n));S.push(o);const m=canon(S);if(!C.has(m))C.set(m,S)}return [...C.values()]}
function pairs(n){let out=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)out.push([i,j]);return out}
function make(n,R){const P=pairs(n),m=P.length,F=(1<<m)-1,own=new Int32Array(F+1);own.fill(-1);
const H=[],fib=new Int32Array(R.length),fix=new Int32Array(R.length),x=new Int8Array(n);
for(let i=0;i<R.length;i++){let G=R[i],hp=0;
 function dfs(j,S){if(j===n){hp++;let a=0;for(let k=0;k<m;k++){let [z,w]=P[k];if((G[x[w]]>>x[z])&1)a|=1<<k;}
 if(own[a]<0){own[a]=i;fib[i]++;}else if(own[a]!==i)throw Error("iso");
 return;}
 let V=j?G[x[j-1]]&S:S; for(;V;V&=V-1){let b=V&-V;x[j]=31-Math.clz32(b);dfs(j+1,S^b);}
 }dfs(0,(1<<n)-1);
 H[i]=hp;
}
const rev=P.map(([a,b])=>P.findIndex(([i,j])=>i===n-1-b&&j===n-1-a));
const refl=new Int32Array(F+1),con=new Int32Array(R.length);con.fill(-1);
for(let t=0;t<=F;t++){if(own[t]<0)throw Error("unowned");if(t){let b=t&-t;refl[t]=refl[t^b]|1<<rev[31-Math.clz32(b)];}
 let i=own[t],j=own[refl[t]];if(con[i]<0)con[i]=j;else if(con[i]!==j)throw Error("converse");
 if(t===refl[t])fix[i]++;
}
const merge=new Int32Array(R.length),sheet=new Uint8Array(R.length),node=[];
for(let j=0;j<R.length;j++){let k=con[j];if(j>k){merge[j]=merge[k];sheet[j]=1;}else{merge[j]=node.length;node.push(j);}}
return {n,P,own,F,H,fib,fix,refl,con,merge,sheet,node,R};
}
function charts(I,prev){const {n,P,own,F,H,fib,fix,refl,con,merge,sheet,node,R}=I;
const M=node.length,E=new Map(),N=new Map(),bf=new Int32Array(R.length),both=new Uint32Array(M),targets=node.map(j=>[127,163].includes(H[j]));
const qtargets=new Map();node.forEach((x,i)=>{if(targets[i])qtargets.set(i,{id:i,root:R[x],H:H[x],aut:H[x]/fib[x],SC:con[x]===x,bl:fix[x],sameH:0,sign:[0,0,0],partners:new Set(),classes:new Set(),profiles:new Set(),fibreTriples:new Set(),ordinaryFlips:[]})});
for(let [i,z] of qtargets){let al=R[node[i]].slice();for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){al[a]^=1<<b;al[b]^=1<<a;z.ordinaryFlips.push(directH(al));al[a]^=1<<b;al[b]^=1<<a;}}
const lp=new Int32Array(P.length),rp=new Int32Array(P.length);
const trans={sum:0,byTyp:{},blueByTyp:{},threeWay:0,sigDistinct:0}, childrenBy=new Map();
for(let i=0;i<P.length;i++){let [a,b]=P[i];if(prev){lp[i]=b<n-1?prev.P.findIndex(([u,v])=>u===a&&v===b):-1;rp[i]=a>0?prev.P.findIndex(([u,v])=>u===a-1&&v===b-1):-1;}}
const left=new Int32Array(F+1),right=new Int32Array(F+1);
let L=0,Rloops=0,BL=0,blOrig=0,brOrig=0,directCross=0;let equalEdges=0,blueDegree=new Int32Array(M),mixed=0;
for(let t=0;t<=F;t++){if(t){let b=t&-t,k=31-Math.clz32(b);left[t]=left[t^b]|(lp[k]<0?0:1<<lp[k]);right[t]=right[t^b]|(rp[k]<0?0:1<<rp[k]);}
let a=own[t],b=own[F^t],u=merge[a],v=merge[b];
if(prev&&(n<=7||targets[u])){const l=prev.merge[prev.own[left[t]]],r=prev.merge[prev.own[right[t]]];const z=childrenBy.get(u)||new Set();z.add(Math.min(l,r)*prev.node.length+Math.max(l,r));childrenBy.set(u,z);
if(targets[u]){let t0=qtargets.get(u);t0.fibreTriples.add((Math.min(l,r)*prev.node.length+Math.max(l,r))*M+v);}}
if(targets[u]){const z=qtargets.get(u);z.classes.add(b);z.partners.add(v);if(H[a]===H[b])z.sameH++;
z.sign[refl[t]===t?0:con[b]===b?1:2]++;}
if(t>=(F+1)/2)continue;
const k=Math.min(u,v)*M+Math.max(u,v),z=E.get(k)||[0,0];let blue=refl[t]===t;z[blue?0:1]++;E.set(k,z);
if(H[a]===H[b])equalEdges++;
if(u===v){L++;if(blue)BL++;if(a===b){Rloops++;if(blue)blOrig++;else brOrig++;}else directCross++;}
if(blue){blueDegree[u]++;blueDegree[v]++;continue;}
if(con[a]===a||con[b]===b)continue;
const s=sheet[a]^sheet[b],sz=N.get(k)||[0,0];sz[s]++;N.set(k,sz);
}
let signHist={sameOnly:0,crossOnly:0,both:0,loopSame:0,loopCross:0,loopBoth:0},maxN=0,topPairs=[],simple=Array.from({length:M},()=>new Map()),all=Array.from({length:M},()=>[]);
for(const [k,x] of N){if(x[0]%2||x[1]%2)throw Error("pair parity");let u=Math.floor(k/M),v=k%M;let typ=x[0]&&x[1]?2:x[0]?0:1;
signHist[(u===v?["loopSame","loopCross","loopBoth"]:["sameOnly","crossOnly","both"])[typ]]++;
if(x[0]+x[1]>maxN){maxN=x[0]+x[1];topPairs=[];}if(x[0]+x[1]===maxN)topPairs.push([u,v,...x,H[node[u]],H[node[v]]]);
if(typ===2){both[u]++;if(u!==v)both[v]++;}
if(u!==v&&typ!==2){simple[u].set(v,typ);simple[v].set(u,typ);}
for(let s=0;s<2;s++)if(x[s]){all[u].push([v,s]);if(u!==v)all[v].push([u,s]);}
}
function balance(ad,mapper){let vis=new Int8Array(M);vis.fill(-1);let a={bal:0,unbal:0,isolated:0,largest:0,bigBad:0};
for(let i=0;i<M;i++)if(con[node[i]]!==node[i]&&vis[i]<0){let Q=[i];vis[i]=0;let bad=false;for(let z=0;z<Q.length;z++){let u=Q[z];for(let [v,e] of mapper(ad[u])){let s=vis[u]^e;if(vis[v]===-1){vis[v]=s;Q.push(v);}else if(vis[v]!==s)bad=true;}}
if(bad)a.unbal++;else a.bal++;if(Q.length===1&&(ad[i].size??ad[i].length)===0)a.isolated++;if(Q.length>a.largest)a.largest=Q.length;if(bad&&Q.length>a.bigBad)a.bigBad=Q.length;
}
return a;
}
let tris=[0,0],witness=null;
for(let u=0;u<M;u++)for(let [v,x] of simple[u])if(v>u)for(let [w,y] of simple[u])if(w>v&&simple[v].has(w)){let odd=x^y^simple[v].get(w);tris[odd]++;if(odd&&!witness)witness=[u,v,w,[x,y,simple[v].get(w)],...[u,v,w].map(i=>R[node[i]])];}
const ad=Array.from({length:M},()=>[]);let B=0,K=0,bluePairs=0,blackPairs=0,overlapColors=0,maxB=0,maxK=0;
for(const [key,z] of E){const [b,k]=z;let u=Math.floor(key/M),v=key%M;if(k&1)throw Error("black pairing");B+=b;K+=k;
if(b)bluePairs++;if(k)blackPairs++;if(b&&k)overlapColors++;
maxB=Math.max(b,maxB);maxK=Math.max(k,maxK);
ad[u].push([v,b,k,+(u===v)]);if(u!==v)ad[v].push([u,b,k,0]);}
function WL(start){let col=start, rounds=[], old=-1,next=[];
while(true){const table=new Map();next=ad.map((L,u)=>{let desc=new Map();for(let [v,b,k,l] of L){let id=col[v]*2+l,z=desc.get(id)||[0,0];z[0]+=b;z[1]+=k;desc.set(id,z);}
 let x=col[u]+"|"+[...desc].sort((a,b)=>a[0]-b[0]).map(([c,[b,k]])=>c+":"+b+","+k).join(";");if(!table.has(x))table.set(x,table.size);return table.get(x);});
if(table.size===old)break;rounds.push(table.size);old=table.size;col=next;
}
return rounds;
}
const hist={};for(let i=0;i<R.length;i++){const h=H[i];if(!hist[h])hist[h]=[0,0];hist[h][0]++;if(con[i]===i)hist[h][1]++;}
for(const [i,z] of qtargets){for(const a of ["partners","classes","fibreTriples"]){z[a+"N"]=z[a].size;delete z[a];}let child=childrenBy.get(i)||new Set();z.childPairs=child.size;z.mixedVoltageNeighbors=both[i];z.ordinaryFlips=z.ordinaryFlips.sort((a,b)=>a-b);z.AntipodeHitsOther=ad[i].filter(([v])=>[127,163].includes(H[node[v]])&&H[node[v]]!==z.H).map(([v,b,k])=>[v,b,k]);z.hypotenuseOnly=0;}
const tset=[...qtargets.values()];let crossArcs=[];
if(n>=3){const ix=P.findIndex(([a,b])=>a===0&&b===n-1);for(let t=0;t<=F;t++)if(!(t>>ix&1)){let a=own[t],b=own[t^(1<<ix)];if([H[a],H[b]].sort((a,b)=>a-b).join()==="127,163"){if(crossArcs.length<1)crossArcs.push([t,a,b,R[a],R[b]]);else break;}}}
const qhist={};for(let j of node){const h=H[j];qhist[h]=(qhist[h]||0)+1;}
return {n,nClass:R.length,SC:node.filter(j=>con[j]===j).length,M,B,K,L,Rloops,BL,blOrig,brOrig,directCross,bluePairs,blackPairs,overlapColors,maxB,maxK,equalEdges,maxN,topPairs,signHist,stable:balance(simple,x=>x),all:balance(all,x=>x),tris,witness,wl:WL(node.map(()=>0)),targets:tset,focus:[127,163].map(h=>[h,hist[h]||[0,0],qhist[h]||0]),crossArcs,childPairs:{classes:childrenBy.size,max:Math.max(0,...[...childrenBy.values()].map(S=>S.size))}};
}
function directH(R){let n=R.length,F=(1<<n)-1,D=new Int32Array((F+1)*n);
for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
for(let m=1;m<F;m++)for(let i=0;i<n;i++){let w=D[m*n+i];if(w)for(let a=R[i]&~m;a;a&=a-1){let b=a&-a;D[(m|b)*n+31-Math.clz32(b)]+=w;}}
let r=0;for(let i=0;i<n;i++)r+=D[F*n+i];return r}
function run(out){let R=[[0]],p=null;
for(let n=2;n<=8;n++){R=reps(R);if(n===2)continue;const a=make(n,R),b=charts(a,p);out(b);p=a;}
}


function canon2(R){const n=R.length, score=R.map(bitcount);
 let p=Array.from({length:n},(_,i)=>i).sort((a,b)=>score[a]-score[b]),C=[];
 for(const i of p){if(!C.length||score[C.at(-1)[0]]!==score[i])C.push([]);C.at(-1).push(i);}
 for(;;){let masks=C.map(L=>L.reduce((t,i)=>t|(1<<i),0)),D=[];
  for(const cell of C){if(cell.length===1){D.push(cell);continue;}
    const g=cell.map(i=>[masks.reduce((a,x)=>a*10+bitcount(x&R[i]),0),i]).sort((a,b)=>a[0]-b[0]);
    for(let j=0;j<g.length;j++){if(j===0||g[j][0]!==g[j-1][0])D.push([]);D.at(-1).push(g[j][1]);}
  }if(D.length===C.length)break;C=D;}
 p=C.flat();const end=C.flatMap((L,i)=>L.map(()=>i));let B=Infinity;
 function go(k){if(k===n){let m=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)m=2*m+((R[p[a]]>>p[b])&1);if(m<B)B=m;return;}for(let i=k;i<n&&end[i]===end[k];i++){[p[i],p[k]]=[p[k],p[i]];go(k+1);[p[i],p[k]]=[p[k],p[i]];}}
 go(0);return B;
}
function bitcount(x){let n=0;while(x){x&=x-1;n++}return n;}
function reps2(prev,notify){const n=prev[0].length,Q=new Map();for(let k=0;k<prev.length;k++){const R=prev[k];
 for(let o=0;o<(1<<n);o++){const S=R.map((r,i)=>r|((((o>>i)&1)^1)<<n));S.push(o);const key=canon2(S);if(!Q.has(key))Q.set(key,S);}
 if(notify&&k%1500===0)notify(k,Q.size);
}return Q;}
function converse(R){const n=R.length;return R.map((r,i)=>((1<<n)-1)^(1<<i)^r);}
function cut(R,i){return R.filter((_,j)=>i!==j).map(x=>(x&((1<<i)-1))|((x>>(i+1))<<i));}

function children(R,target){const n=R.length,F=(1<<n)-1;
const rev=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((R[i]>>j)&1)rev[j]|=1<<i;
function dp(B){let D=new Float64Array((F+1)*n);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;for(let m=1;m<F;m++)for(let i=0;i<n;i++){const v=D[m*n+i];if(v)for(let q=B[i]&F&~m;q;q&=q-1){let w=q&-q,j=31-Math.clz32(w);D[(m|w)*n+j]+=v}}return D}
let E=dp(R),S=dp(rev),C=Array.from({length:n},()=>Array(n).fill(0));
for(let m=1;m<F;m++){let u=m*n,v=(F^m)*n;
for(let i=0;i<n;i++){if(!E[u+i])continue;for(let j=0;j<n;j++)C[i][j]+=E[u+i]*S[v+j];}}
let out=[];
for(let o=1;o<F;o++){let h=0;for(let i=0;i<n;i++){if((o>>i)&1)h+=S[F*n+i];else{h+=E[F*n+i];for(let j=0;j<n;j++)if((o>>j)&1)h+=C[i][j];}}if(h===target){let T=[...R.map((r,i)=>r|(((o>>i&1)^1)<<n)),o];out.push({o,T});}}
return out;
}
const assert = require("node:assert/strict");
const a=[190,252,56,48,224,64,13,108],b=[190,188,56,48,224,64,15,108];
assert.deepEqual([directH(a),directH(b),directH(a.map((v,i)=>v&b[i]))],[127,163,119]);
const K=[94,60,408,368,224,453,390,267,19],L=[94,60,408,368,224,453,390,11,147];
const sorted=(a)=>a.sort((a,b)=>a-b);
const rawDeck=(R)=>sorted(R.map((_,i)=>canon2(cut(R,i))));
assert.deepEqual(rawDeck(K),rawDeck(L));
assert.deepEqual([directH(K),directH(L)],[2919,2917]);
assert.equal(canon2(K),canon2(converse(K)));
assert.equal(canon2(L),canon2(converse(L)));
if(process.argv.includes("--sheets"))run(x=>console.log(JSON.stringify(x)));
if(process.argv.includes("--decks")||process.argv.includes("--cores")){
 let m=new Map([[0,[0]]]),prev;const nmax=process.argv.includes("--decks")?9:8;
 for(let n=2;n<=nmax;n++){
  prev=m;m=reps2([...m.values()]);
  if(n>=3&&process.argv.includes("--decks")){
   let p=new Map([...prev].map(([c,r])=>[c,Math.min(c,canon2(converse(r)))]));
   let count=0,D=new Map;
   for(const [c,r] of m){if(c>canon2(converse(r)))continue;count++;
     let key=sorted(r.map((_,i)=>p.get(canon2(cut(r,i))))).join();
     let d=D.get(key)??[];d.push(r);D.set(key,d);
   }
   console.log(n,count,D.size);
   assert.equal(count,[0,0,0,2,3,10,34,272,3528,97144][n]);
   assert.equal(D.size,[0,0,0,1,3,8,34,267,3528,97141][n]);
   if(n===9)console.log([...D.values()].filter(x=>x.length>1).map(pair=>pair.map(directH)));
  }
 }
 if(process.argv.includes("--cores")){
  function strong(R){let F=(1<<R.length)-1,a=1,b=1;
    for(let i=0;i<R.length;i++)for(let j=0;j<R.length;j++){if(a>>j&1)a|=R[j];if(R[j]&b)b|=1<<j;}
    return a===F&&b===F;}
  let small=[...m.values()].filter(x=>directH(x)<=163);
  for(let h of [127,163]){let C=new Map;for(let R of small)for(let {T} of children(R,h))if(strong(T))C.set(canon2(T),T);
    console.log(h,C.size,[...C].filter(([c,r])=>c===canon2(converse(r))).length);
    assert.deepEqual([C.size,[...C].filter(([c,r])=>c===canon2(converse(r))).length],h===127?[3,1]:[8,0]);}
 }
}
