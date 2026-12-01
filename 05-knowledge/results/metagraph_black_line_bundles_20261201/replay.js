"use strict";
const check=(p,msg)=>{if(!p)throw Error(msg||"check failed")};
function study(n, visit=()=>{}){
  const pos=Array.from({length:n},()=>Array(n).fill(-1)), pairs=[];
  for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){
    pos[i][j]=pairs.length;pairs.push([i,j]);
  }
  const N=1<<pairs.length, all=N-1, full=(1<<n)-1;
  const mirror=pairs.map(([i,j])=>pos[n-1-j][n-1-i]);
  const rev=x=>{let r=0;while(x){const y=x&-x;x^=y;r|=1<<mirror[31-Math.clz32(y)]}return r};
  const C=new Int32Array(N).fill(-1), size=[], outs=new Int32Array(n), path=new Int32Array(n);
  for(let x=0;x<N;x++)if(C[x]<0){
    outs.fill(0);
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      if(j>i+1&&(x&(1<<pos[i][j])))outs[j]|=1<<i;else outs[i]|=1<<j;
    }
    let slots=0;
    const dfs=(used,d,v)=>{
      path[d-1]=v;
      if(d===n){
        let y=0;
        for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];if(outs[path[j]]&(1<<path[i]))y|=1<<k}
        if(C[y]<0){C[y]=x;slots++}else check(C[y]===x,"class overlap");
        return;
      }
      let next=outs[v]&~used&full;
      while(next){const z=next&-next;next^=z;dfs(used|z,d+1,31-Math.clz32(z))}
    };
    for(let i=0;i<n;i++)dfs(1<<i,1,i);
    check(slots%2===1,"odd fibre");size[x]=slots;
  }
  const bar=x=>C[rev(x)], buckets=new Map();
  let blue=0,black=0;
  for(let x=0;x<N;x++){
    const y=all^x;if(x>y)continue;
    const z=rev(x);
    if(z===x){blue++;continue}
    check(z!==y,"half pair");black++;
    if(x>Math.min(z,all^z))continue;
    const c=C[x],d=C[y],u=Math.min(c,bar(c)),v=Math.min(d,bar(d));
    const a=Math.min(u,v),b=Math.max(u,v),key=a*N+b;
    const type=+(a!==bar(a)) + +(b!==bar(b));
    const s=type===2 ? (+ (u!==c)) ^ (+ (v!==d)):0;
    let e=buckets.get(key);
    if(!e)buckets.set(key,e={a,b,type,m:[0,0],w:[[],[]]});
    if(e.w[s].length<5)e.w[s].push(x);
    e.m[s]++;
  }
  const hist={},loops=[0,0,0], counts=[0,0,0], opposite=[],top=[];
  let mixed=0, signedBundles=0,max=0;
  for(const e of buckets.values()){
    const t=e.m[0]+e.m[1];max=Math.max(max,t);if(t>1)mixed++;
    if(e.a===e.b)loops[e.type]++;
    counts[e.type]++;
    hist[t]=(hist[t]||0)+1;
    signedBundles+=+(e.m[0]>0)+ +(e.m[1]>0);
    const detail={...e,sizes:[size[e.a],size[e.b]],converses:[bar(e.a),bar(e.b)]};
    visit(detail);
    if(e.m[0]&&e.m[1])opposite.push(detail);
    if(t>=max)top.push(detail);
  }
  return {n,classes:size.filter(Boolean).length,blue,black,orbits:black/2,counts,loops,hist,mixed,signedBundles,oppositeCount:opposite.length,oppositeLoop:opposite.find(e=>e.a===e.b)||null,opposite:opposite.slice(0,3),max,top:top.filter(e=>e.m[0]+e.m[1]===max).slice(0,3)};
}

// Independent alignment count: enumerate relative vertex bijections, not tilings.
function align(n, x, y) {
  const build=x=>{
    const M=Array.from({length:n},()=>Array(n).fill(0));let k=0;
    for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)M[i][j]=1-2*((x>>k++)&1);
    for(let i=0;i+1<n;i++)M[i][i+1]=1;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)M[j][i]=-M[i][j];
    return M;
  };
  const A=build(x), B=build(y), pi=[], ans=[0,0,0,0,0,0];
  const aut=(X,Y)=>X.every((r,i)=>r.every((v,j)=>v===Y[pi[i]][pi[j]]));
  const dfs=used=>{
    if(pi.length<n){for(let v=0;v<n;v++)if(!(used&(1<<v))){pi.push(v);dfs(used|(1<<v));pi.pop()}return}
    ans[0]+=+aut(A,A);ans[1]+=+aut(B,B);
    const sc=A.map((r,i)=>r.reduce((s,v,j)=>s+v+B[pi[i]][pi[j]],0)).sort((a,b)=>a-b);
    if(sc[0]!==-2||sc[n-1]!==2||sc.slice(1,-1).some(Boolean))return;
    ans[2]++;
    const out=A.map((r,i)=>r.flatMap((v,j)=>v===1&&B[pi[i]][pi[j]]===1?[j]:[]));
    const indeg=Array(n).fill(0);
    for(const targets of out)for(const j of targets)indeg[j]++;
    if(out.some(a=>a.length>1)||indeg.some(a=>a>1))return;
    ans[3]++;
    const s=indeg.indexOf(0);if(s<0)return;
    let cur=s,seen=0;
    while(cur!==undefined&&!(seen&(1<<cur))){seen|=1<<cur;cur=out[cur][0]}
    if(seen!==(1<<n)-1||cur!==undefined)return;
    ans[4]++;
  };
  dfs(0);ans[5]=ans[4]/ans[0]/ans[1];
  return ans;
}

const expected=[
  [5,12,12,12,0,0,1],
  [6,56,240,159,48,20,7],
  [7,456,8064,5880,1599,376,8],
  [8,6880,523264,436580,69692,18368,13],
];
function run(){
 for(const [n,c,q,b,p,s,m] of expected){
   const r=study(n);
   check(r.classes===c&&r.orbits===q&&r.counts.reduce((a,b)=>a+b,0)===b&&r.mixed===p&&r.oppositeCount===s&&r.max===m,`size ${n}`);
   check(Object.entries(r.hist).reduce((a,[k,v])=>a+(+k)*v,0)===q,"histogram totals");
   if(n===6){
     check(JSON.stringify(r.oppositeLoop?.m)==="[1,1]"&&r.oppositeLoop.a===29);
     check(JSON.stringify(r.top[0].m)==="[4,3]");
   }
   if(n===7)check(r.top.some(e=>e.a===921&&e.b===1340&&e.m[0]===4&&e.m[1]===4));
   if(n===8)check(r.top[0].a===22068&&r.top[0].b===58488&&r.top[0].m[0]===8);
   console.log(JSON.stringify(r));
 }
 for(const [n,a,b,k] of [[6,29,29,2],[6,29,43,2],[6,42,92,4],[6,42,106,3],[7,921,1340,4],[7,921,1429,4]])check(align(n,a,b)[5]===k,"independent alignment count");
}

if(require.main===module)run();
module.exports={study,align};
