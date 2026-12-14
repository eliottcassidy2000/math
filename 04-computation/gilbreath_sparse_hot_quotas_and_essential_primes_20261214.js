"use strict";
function run(q, cap=1e7, pset=[3,5,7,11,13,17,19,23,29,31,37,41,43,47], D=46, stop=1,H=6,K=2){
const ps=pset.filter(p=>p!==q), F=ps.map(p=>p>=32?-1:(2**p-1)|0), Fh=ps.map(p=>p<=32?0:(2**(p-32)-1)|0);
const l=Array.from({length:D+1},()=>new Uint8Array(D+1)),r=Array.from({length:D+1},()=>new Uint8Array(D+1));
const ms=Array.from({length:D+1},()=>new Int32Array(ps.length)),hs=Array.from({length:D+1},()=>new Int32Array(ps.length)), es=Array.from({length:D+1},()=>new Uint8Array(ps.length));
const gs=[4,0,3,2,1,6,5,7,8,9,10,11,12].filter(x=>x<=H);const hits=[],hist=new Uint32Array(D+1);let nodes=0;
function add(t,g,left){
const d=t+1, src=left?l[t]:r[t],dst=left?l[d]:r[d],keep=left?r:l;
dst[0]=g;for(let i=0;i<=t;i++)dst[i+1]=Math.abs(dst[i]-src[i]);
const a=dst[d];if(d>=4&&(a<=1||(left&&dst[t]>=2&&t>=4)))return false;
for(let j=0;j<ps.length;j++){const p=ps[j],s=(g+1)%p,e=(es[t][j]+s)%p;let m=ms[t][j],h=hs[t][j];
if(left){
 if(p<32) m=(((m<<s)|(m>>>(p-s)))&F[j])|1;
 else if(s){const k=p-s;let lo=m<<s|1,hi=(h<<s)|(m>>>(32-s));if(k<32)lo|=(m>>>k)|(h<<(32-k));else if(k===32)lo|=h;else lo|=h>>>(k-32); m=lo;h=hi&Fh[j];}else m|=1;
}else if(e<32)m|=1<<e;else h|=1<<(e-32);
if(m===F[j]&&h===Fh[j])return false;
ms[d][j]=m;hs[d][j]=h;es[d][j]=e;
}
for(let i=0;i<=t;i++)keep[d][i]=keep[t][i];keep[d][d]=a;
return true;
}
function dfs(t,w,h){
nodes++;hist[t]++;
if(t===D){hits.push(w);return;}
if(nodes>=cap||hits.length>=stop)return;
for(let g of gs)if(h+(g>=4)<=K)for(let left of [false,true]){if(left&&t<4)continue;if(add(t,g,left)){dfs(t+1,left?g+w:w+g,h+(g>=4));if(nodes>=cap||hits.length>=stop)return;}}
}
ms[0].fill(1);
for(let g of gs){
for(let j=0;j<ps.length;j++){const e=(g+1)%ps[j];es[0][j]=e;ms[0][j]=1|(1<<e);}
l[0][0]=r[0][0]=g;dfs(0,''+g,+(g>=4));if(nodes>=cap||hits.length>=stop)break;
}
return {q,nodes,hits,hist:[...hist]};}
const w2=[[3,"4400030100222303220223210200"],[5,"2212201202164010221202102210"],[7,"3120212013210101610153210120"],[11,"0543210123210212310123213123"],[13,"2212310123213123221231010543"],[17,"0123101232102123210161253212"]],w3=[[3,"032303212220222003030103044400200"],[5,"021220101202104040104012322212220"],[7,"120242204010123212202224021012321"],[11,"022212321040401232104321021231010"],[13,"120210123222123212343432101232105"],[17,"161010132120123210123216512322123"]],w7=[[3,"00030302022301440003212220010120200"],[5,"22232221220120210401022720210221220"],[7,"01202401232101232122022105210123210"],[11,"22321222321012021070422202122202221"],[13,"20132131322212021070510120212232221"]],extra=[[23,"010132122322212021087012310123222123101",8,2,38]];
const tab=[[6,2,27,17,20,"101013212012321012321651223"],[6,3,32,17,20,"01013212232134324321523221231010"],[6,4,36,17,2,"223215232212312232152322123101054010"],[7,2,34,13,2,"1010132120123210132107072321223210"],[8,2,38,23,4,"01013212232221202108701231012322212312"],[9,2,38,23,4,"01013212232221202108701231012322212312"]],ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47];
function check(w,p,H,K,D){let r=[...w].map(Number),s=[0];if(r.length!==D+1||r.some(x=>x>H)||r.filter(x=>x>=4).length>K)throw Error("word "+w);for(let a of r)s.push(s.at(-1)+2*(a+1));while(r.length>1)r=r.slice(1).map((a,i)=>Math.abs(a-r[i]));if(r[0]<2||ps.filter(q=>new Set(s.map(a=>a%q)).size===q).join()!==(p?String(p):""))throw Error("invalid "+w);return r[0];}
for(const [H,K,D,witnesses] of [[6,2,27,w2],[6,3,32,w3],[7,2,34,w7]])for(const [p,w] of witnesses)check(w,p,H,K,D);
for(const [p,w,h,k,d] of extra)check(w,p,h,k,d);
for(const [h,k,d,wheel,count,w] of tab){
 check(w,0,h,k,d-1);
 const a=run(0,2000000,ps.filter(p=>p>2&&p<=wheel),d,1,h,k);
 if(a.nodes>=2000000||a.hits.length)throw Error("upper "+h+","+k);
 const b=run(0,2000000,ps.slice(1),d,1,h,k);
 if(b.nodes>=2000000||b.hits.length||b.hist[d-1]!==count)throw Error("count "+h+","+k);
}
console.log({tab,w2,w3,w7,extra});

// Four-hot exchange: the five singleton exhaustions and the paired one.
const x=[[3,"2200321020223014444030120222323200201"],[5,"1202104040104016102212222010221232221"],[7,"3401013212234312322125523221231012232"],[11,"0123213123131321312321234345012321016"],[13,"0123221231250543210123210212310101612"]],pair="2152321232216521231012321021232101613";
for(const [p,w] of x)check(w,p,6,4,36);
function exact(w){let r=[...w].map(Number),s=[0];if(w.length!==37||r.some(g=>g>6)||r.filter(g=>g>=4).length>4)throw Error("word");for(let g of r)s.push(s.at(-1)+2*(g+1));while(r.length>1)r=r.slice(1).map((g,i)=>Math.abs(g-r[i]));return [r[0],ps.filter(p=>new Set(s.map(a=>a%p)).size===p)];}
const [ap,pairPrimes]=exact(pair);
if(ap<2||pairPrimes.join()!=="17,23")throw Error("pair exhaustion");
const alt=run(0,2000000,[3,5,7,11,13,23],36,1,6,4);
if(alt.nodes!==692562||alt.hits.length||alt.hist[35]!==2)throw Error("alternative wheel");
console.log({altWheel:[3,5,7,11,13,23],x,pair});
