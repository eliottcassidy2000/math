// Exact five-state density-one source exclusion, bounded controls.
// All positive cut gains are independently checked by Kruskal.
const r64=(()=>{
const NN=5, NT=5**7, scale=1000000, L3=1584963,U=64,H=64;
function blockPhases(T,mask){let c=Array.from({length:NN},(_,i)=>mask>>i&1),one=c.slice(),zero=c.map(x=>1-x),seen=new Map(),ph=[];for(;;){let key=[...c,...one,...zero].join(",");if(seen.has(key))return ph.slice(seen.get(key));seen.set(key,ph.length);ph.push({c,one,zero});let m=new Map;c=T.map(r=>{let key=c[r[0]]+","+c[r[1]];if(!m.has(key))m.set(key,m.size);return m.get(key)});one=T.map(r=>one[r[0]]&one[r[1]]);zero=T.map(r=>zero[r[0]]&zero[r[1]])}}
function flow(n,edges,source,sink){let G=Array.from({length:n},()=>[]);for(let [a,b,w] of edges){let x={v:b,c:w,rev:G[b].length},y={v:a,c:0,rev:G[a].length};G[a].push(x);G[b].push(y)}let total=0;
for(;;){let lev=new Int32Array(n).fill(-1),q=[source];lev[source]=0;for(let i=0;i<q.length;i++){let x=q[i];for(let e of G[x])if(e.c>0&&lev[e.v]<0){lev[e.v]=lev[x]+1;q.push(e.v)}}if(lev[sink]<0){return {total,reach:lev}}let ptr=new Int32Array(n);function dfs(x,v){if(x===sink)return v;for(;ptr[x]<G[x].length;ptr[x]++){let e=G[x][ptr[x]];if(e.c>0&&lev[e.v]===lev[x]+1){let a=dfs(e.v,Math.min(v,e.c));if(a){e.c-=a;G[e.v][e.rev].c+=a;return a}}}return 0}for(;;){let v=dfs(source,1e15);if(!v)break;total+=v}}
}
function cut(ss,ph,U,H){let edges=[],id=U+2,source=U,sink=U+1,INF=1e15,sum=0;
function trie(past){let root={children:new Map(),anchor:true,id:-1,terms:[]};function insert(word,anchor,u){let x=root;for(let y of word){if(!x.children.has(y))x.children.set(y,{children:new Map(),anchor:false,id:-1,terms:[]});x=x.children.get(y);if(anchor)x.anchor=true}if(u>=0)x.terms.push(u)}
let odd=ph.one.findIndex(x=>x),even=ph.zero.findIndex(x=>x);if(!past){insert(ss.slice(0,H).map(s=>ph.c[s]),true,-1);if(odd>=0)insert(Array(H).fill(ph.c[odd]),true,-1);if(even>=0)insert(Array(H).fill(ph.c[even]),true,-1)}else if(odd>=0)insert(Array(U).fill(ph.c[odd]),true,-1);
for(let u=1;u<=U;u++)insert((past?ss.slice(0,u).reverse():ss.slice(u,u+H)).map(s=>ph.c[s]),false,u-1);
// Compress chains, preserving anchor changes and all terminals.
function walk(x,parent,cost){let c=cost+(x.anchor?0:(past?L3:scale));if(x.children.size===1&&!x.terms.length){walk([...x.children.values()][0],parent,c);return}let v=id++;if(c)edges.push([v,sink,c]);if(parent>=0)edges.push([v,parent,INF]);for(let u of x.terms)edges.push([u,v,INF]);for(let y of x.children.values())walk(y,v,0)}
for(let x of root.children.values())walk(x,-1,0)}
trie(false);trie(true);for(let u=1;u<=U;u++){let w=(H+u)*scale;sum+=w;edges.push([source,u-1,w])}let f=flow(id,edges,source,sink),I=Array.from({length:U},(_,i)=>i+1).filter(u=>f.reach[u-1]>=0);return {gain:sum-f.total,I}
}
function verify(ss,ph,I,U,H){let n=I.length,edges2=[],edges3=[];let odd=ph.one.findIndex(x=>x),even=ph.zero.findIndex(x=>x);function match(u,v,past){let h=0;if(past){while(h<Math.min(u,v)&&ph.c[ss[u-1-h]]===ph.c[ss[v-1-h]])h++}else while(h<H&&ph.c[ss[u+h]]===ph.c[ss[v+h]])h++;return h}
for(let i=0;i<n;i++){let u=I[i],f=match(u,0,false),a=0,b=0;while(odd>=0&&a<H&&ph.c[ss[u+a]]===ph.c[odd])a++;while(even>=0&&b<H&&ph.c[ss[u+b]]===ph.c[even])b++;edges2.push([i,n,Math.max(f,a,b)]);a=0;while(odd>=0&&a<u&&ph.c[ss[u-1-a]]===ph.c[odd])a++;edges3.push([i,n,a]);for(let j=0;j<i;j++){edges2.push([i,j,match(u,I[j],false)]);edges3.push([i,j,match(u,I[j],true)])}}
function mst(E){let P=Array.from({length:n+1},(_,i)=>i),w=0;function f(x){while(P[x]!==x)x=P[x];return x}for(let [a,b,c] of E.sort((a,b)=>b[2]-a[2])){let x=f(a),y=f(b);if(x!==y){P[x]=y;w+=c}}return w}
let b2=mst(edges2),b3=mst(edges3),s=I.reduce((a,b)=>a+b,0),e2=s+b2,e3=s-b3;let exact=e3<0||2n**BigInt(e2)>3n**BigInt(e3);return {b2,b3,s,exact,gap:e2*scale-e3*L3}}
let stats={transition:0,masks:0,word:0,cut:0},survive=[],witness=[];
for(let p=0;p<NT;p++){let q=p,T=[[0,0],[1,1],[0,0],[0,0],[0,0]];for(let i of [1,4,5,6,7,8,9]){T[i>>1][i&1]=q%5;q=Math.floor(q/5)}let R=new Set([1]);for(let z=0;z<5;z++)for(let i=0;i<5;i++)if(T[i].some(x=>R.has(x)))R.add(i);if(R.size<5)continue;let ss=[0];for(let i=1;i<2*U+1;i++)ss.push(T[ss[i>>1]][i&1]);if(new Set(ss).size<5||!(ss.indexOf(2)<ss.indexOf(3)&&ss.indexOf(3)<ss.indexOf(4)))continue;stats.transition++;
for(let mask=2;mask<31;mask++)if(mask&2){stats.masks++;let phases=blockPhases(T,mask),ok=true;
for(let ph of phases){let labels=ss.map(s=>ph.c[s]),lcp=new Uint16Array(2*U+2); // short horizon
for(let i=2*U-1;i>=0&&ok;i--)for(let j=i+1;j<=2*U;j++){let h=labels[i]===labels[j]?Math.min(H,1+lcp[j+1]):0;lcp[j]=h;if(i<=U&&j<=U&&j*584963<h*scale){ok=false;break}}if(!ok)break;for(let u=0;u<=U;u++)if((ph.one[ss[u]]||ph.zero[ss[u]])&&u*584963<scale){ok=false;break}if(!ok)break}
if(!ok)continue;stats.word++;let wit=null;for(let r=0;r<phases.length;r++){let ph=phases[r],res=cut(ss,ph,U,H);if(res.gain>0){let v=verify(ss,ph,res.I,U,H);if(!v.exact)throw Error("unverified cut");if(v.gap<res.gain)throw Error("cut overestimate");wit={p,T,mask,r,...v,I:res.I};break}}if(wit){stats.cut++;witness.push(wit)}else survive.push({p,T,mask,phases})}
}return {stats,survive,witness};
})();
if(r64.stats.transition!==1320||r64.stats.masks!==19800||r64.stats.word!==12067||r64.stats.cut!==10075||r64.survive.length!==1992)throw Error("64 census");
console.log("64",r64.stats);
const r128=(()=>{const INPUT=r64.survive,BOUND=128;
const NN=5, NT=5**7, scale=1000000, L3=1584963,U=BOUND,H=BOUND;
function blockPhases(T,mask){let c=Array.from({length:NN},(_,i)=>mask>>i&1),one=c.slice(),zero=c.map(x=>1-x),seen=new Map(),ph=[];for(;;){let key=[...c,...one,...zero].join(",");if(seen.has(key))return ph.slice(seen.get(key));seen.set(key,ph.length);ph.push({c,one,zero});let m=new Map;c=T.map(r=>{let key=c[r[0]]+","+c[r[1]];if(!m.has(key))m.set(key,m.size);return m.get(key)});one=T.map(r=>one[r[0]]&one[r[1]]);zero=T.map(r=>zero[r[0]]&zero[r[1]])}}
function flow(n,edges,source,sink){let G=Array.from({length:n},()=>[]);for(let [a,b,w] of edges){let x={v:b,c:w,rev:G[b].length},y={v:a,c:0,rev:G[a].length};G[a].push(x);G[b].push(y)}let total=0;
for(;;){let lev=new Int32Array(n).fill(-1),q=[source];lev[source]=0;for(let i=0;i<q.length;i++){let x=q[i];for(let e of G[x])if(e.c>0&&lev[e.v]<0){lev[e.v]=lev[x]+1;q.push(e.v)}}if(lev[sink]<0){return {total,reach:lev}}let ptr=new Int32Array(n);function dfs(x,v){if(x===sink)return v;for(;ptr[x]<G[x].length;ptr[x]++){let e=G[x][ptr[x]];if(e.c>0&&lev[e.v]===lev[x]+1){let a=dfs(e.v,Math.min(v,e.c));if(a){e.c-=a;G[e.v][e.rev].c+=a;return a}}}return 0}for(;;){let v=dfs(source,1e15);if(!v)break;total+=v}}
}
function cut(ss,ph,U,H){let edges=[],id=U+2,source=U,sink=U+1,INF=1e15,sum=0;
function trie(past){let root={children:new Map(),anchor:true,id:-1,terms:[]};function insert(word,anchor,u){let x=root;for(let y of word){if(!x.children.has(y))x.children.set(y,{children:new Map(),anchor:false,id:-1,terms:[]});x=x.children.get(y);if(anchor)x.anchor=true}if(u>=0)x.terms.push(u)}
let odd=ph.one.findIndex(x=>x),even=ph.zero.findIndex(x=>x);if(!past){insert(ss.slice(0,H).map(s=>ph.c[s]),true,-1);if(odd>=0)insert(Array(H).fill(ph.c[odd]),true,-1);if(even>=0)insert(Array(H).fill(ph.c[even]),true,-1)}else if(odd>=0)insert(Array(U).fill(ph.c[odd]),true,-1);
for(let u=1;u<=U;u++)insert((past?ss.slice(0,u).reverse():ss.slice(u,u+H)).map(s=>ph.c[s]),false,u-1);
// Compress chains, preserving anchor changes and all terminals.
function walk(x,parent,cost){let c=cost+(x.anchor?0:(past?L3:scale));if(x.children.size===1&&!x.terms.length){walk([...x.children.values()][0],parent,c);return}let v=id++;if(c)edges.push([v,sink,c]);if(parent>=0)edges.push([v,parent,INF]);for(let u of x.terms)edges.push([u,v,INF]);for(let y of x.children.values())walk(y,v,0)}
for(let x of root.children.values())walk(x,-1,0)}
trie(false);trie(true);for(let u=1;u<=U;u++){let w=(H+u)*scale;sum+=w;edges.push([source,u-1,w])}let f=flow(id,edges,source,sink),I=Array.from({length:U},(_,i)=>i+1).filter(u=>f.reach[u-1]>=0);return {gain:sum-f.total,I}
}
function verify(ss,ph,I,U,H){let n=I.length,edges2=[],edges3=[];let odd=ph.one.findIndex(x=>x),even=ph.zero.findIndex(x=>x);function match(u,v,past){let h=0;if(past){while(h<Math.min(u,v)&&ph.c[ss[u-1-h]]===ph.c[ss[v-1-h]])h++}else while(h<H&&ph.c[ss[u+h]]===ph.c[ss[v+h]])h++;return h}
for(let i=0;i<n;i++){let u=I[i],f=match(u,0,false),a=0,b=0;while(odd>=0&&a<H&&ph.c[ss[u+a]]===ph.c[odd])a++;while(even>=0&&b<H&&ph.c[ss[u+b]]===ph.c[even])b++;edges2.push([i,n,Math.max(f,a,b)]);a=0;while(odd>=0&&a<u&&ph.c[ss[u-1-a]]===ph.c[odd])a++;edges3.push([i,n,a]);for(let j=0;j<i;j++){edges2.push([i,j,match(u,I[j],false)]);edges3.push([i,j,match(u,I[j],true)])}}
function mst(E){let P=Array.from({length:n+1},(_,i)=>i),w=0;function f(x){while(P[x]!==x)x=P[x];return x}for(let [a,b,c] of E.sort((a,b)=>b[2]-a[2])){let x=f(a),y=f(b);if(x!==y){P[x]=y;w+=c}}return w}
let b2=mst(edges2),b3=mst(edges3),s=I.reduce((a,b)=>a+b,0),e2=s+b2,e3=s-b3;let exact=e3<0||2n**BigInt(e2)>3n**BigInt(e3);return {b2,b3,s,exact,gap:e2*scale-e3*L3}}

let remain=[],wit=[];for(let a of INPUT){let ss=[0];for(let i=1;i<=2*U;i++)ss.push(a.T[ss[i>>1]][i&1]);let good=true;
for(let r=0;r<a.phases.length;r++){let ph=a.phases[r],z=cut(ss,ph,U,H);if(z.gain>0){let v=verify(ss,ph,z.I,U,H);if(!v.exact||v.gap<z.gain)throw Error("cut");wit.push({...a,r,...v,I:z.I});good=false;break}}
if(good)remain.push(a)
}return {remain,wit};})();
if(r128.remain.length!==1861||r128.wit.length!==131)throw Error("128 census");
console.log("128",r128.wit.length,r128.remain.length);
const rf=(()=>{const INPUT=r128.remain,BOUND=128;
const NN=5, NT=5**7, scale=1000000, L3=1584963,U=BOUND,H=BOUND;
function blockPhases(T,mask){let c=Array.from({length:NN},(_,i)=>mask>>i&1),one=c.slice(),zero=c.map(x=>1-x),seen=new Map(),ph=[];for(;;){let key=[...c,...one,...zero].join(",");if(seen.has(key))return ph.slice(seen.get(key));seen.set(key,ph.length);ph.push({c,one,zero});let m=new Map;c=T.map(r=>{let key=c[r[0]]+","+c[r[1]];if(!m.has(key))m.set(key,m.size);return m.get(key)});one=T.map(r=>one[r[0]]&one[r[1]]);zero=T.map(r=>zero[r[0]]&zero[r[1]])}}
function flow(n,edges,source,sink){let G=Array.from({length:n},()=>[]);for(let [a,b,w] of edges){let x={v:b,c:w,rev:G[b].length},y={v:a,c:0,rev:G[a].length};G[a].push(x);G[b].push(y)}let total=0;
for(;;){let lev=new Int32Array(n).fill(-1),q=[source];lev[source]=0;for(let i=0;i<q.length;i++){let x=q[i];for(let e of G[x])if(e.c>0&&lev[e.v]<0){lev[e.v]=lev[x]+1;q.push(e.v)}}if(lev[sink]<0){return {total,reach:lev}}let ptr=new Int32Array(n);function dfs(x,v){if(x===sink)return v;for(;ptr[x]<G[x].length;ptr[x]++){let e=G[x][ptr[x]];if(e.c>0&&lev[e.v]===lev[x]+1){let a=dfs(e.v,Math.min(v,e.c));if(a){e.c-=a;G[e.v][e.rev].c+=a;return a}}}return 0}for(;;){let v=dfs(source,1e15);if(!v)break;total+=v}}
}

const Q=4096,DEP=12;
function frac(a,r,past){let n=a.T.length,P=a.phases,period=P.length,phase=(r-DEP%period+period)%period;let M=P[phase].c.map((s,i)=>P[phase].c.map(t=>s===t?Q:0));for(let k=0;k<DEP;k++){let c=P[(phase+k)%period].c;M=M.map((row,i)=>row.map((_,j)=>{let d=past?1:0,x=a.T[i][d],y=a.T[j][d];if(c[x]===c[y])return (Q+M[a.T[i][1-d]][a.T[j][1-d]])/2;return M[x][y]/2}))}return M}
function mat(a,ss,r,past){let ph=a.phases[r],f=frac(a,r,past),size=U+(past?1:2),A=Array.from({length:size},()=>new Float64Array(size)),depth=Array.from({length:size},(_,i)=>i<U?(past?i+1:H)*Q:(past?U:H)*Q),anchor=Array.from({length:size},(_,i)=>i>=U);
function seq(i,h){if(i<U)return past?ss[i-h]:ss[i+1+h];if(!past&&i===U)return ss[h];return 1}
function len(i){return depth[i]/Q}
for(let i=0;i<size;i++)for(let j=0;j<i;j++){let mx=Math.min(len(i),len(j)),h=0;while(h<mx&&ph.c[seq(i,h)]===ph.c[seq(j,h)])h++;let w=h*Q;if(h<mx)w+=f[seq(i,h)][seq(j,h)];A[i][j]=A[j][i]=w}return {A,depth,anchor,size}}
function dendro(d){let {A,depth,anchor,size}=d,E=[];for(let i=0;i<size;i++)for(let j=0;j<i;j++)E.push([i,j,A[i][j]]);E.sort((a,b)=>b[2]-a[2]);let P=Array.from({length:2*size},(_,i)=>i),nodes=depth.map((v,i)=>({dep:v,anchor:anchor[i],child:[],leaf:i<U?i:-1}));function root(x){while(P[x]!==x)x=P[x];return x}for(let [i,j,w] of E){let a=root(i),b=root(j);if(a===b)continue;let z=nodes.length;nodes.push({dep:w,anchor:nodes[a].anchor||nodes[b].anchor,child:[a,b],leaf:-1});P[a]=P[b]=z;if(nodes.length===2*size-1)break}return nodes}
function cut2(a,ss,r){let D=[mat(a,ss,r,false),mat(a,ss,r,true)],trees=D.map(dendro),edges=[],id=U+2,source=U,sink=U+1,INF=1e15,sum=0;
for(let t=0;t<2;t++){let nodes=trees[t],base=id;id+=nodes.length;function go(i,parent,depth){let z=nodes[i],v=base+i;if(parent>=0)edges.push([v,base+parent,INF]);let c=z.anchor?0:(z.dep-depth)*(t?L3:scale);if(c<0)throw Error("nonmonotone");if(c)edges.push([v,sink,c]);if(z.leaf>=0)edges.push([z.leaf,v,INF]);for(let x of z.child)go(x,i,z.dep)}go(nodes.length-1,-1,0)}
for(let u=1;u<=U;u++){let w=(H+u)*Q*scale;sum+=w;edges.push([source,u-1,w])}let flow0=flow(id,edges,source,sink),I=Array.from({length:U},(_,i)=>i+1).filter(u=>flow0.reach[u-1]>=0);return {gain:sum-flow0.total,I,D}}
function verify2(D,I){let weights=[];for(let d of D){let n=I.length,E=[];for(let i=0;i<n;i++){let u=I[i]-1,max=0;for(let j=U;j<d.size;j++)max=Math.max(max,d.A[u][j]);E.push([i,n,max]);for(let j=0;j<i;j++)E.push([i,j,d.A[u][I[j]-1]])}
let P=Array.from({length:n+1},(_,i)=>i),w=0;function f(x){while(P[x]!==x)x=P[x];return x}for(let [a,b,c] of E.sort((a,b)=>b[2]-a[2])){let x=f(a),y=f(b);if(x!==y){P[x]=y;w+=c}}weights.push(w)}
let s=I.reduce((a,b)=>a+b,0)*Q,gap=(s+weights[0])*scale-(s-weights[1])*L3;return {s,b2:weights[0],b3:weights[1],gap,den:Q}}
let remain=[],wit=[];for(let a of INPUT){let ss=[0];for(let i=1;i<=2*U;i++)ss.push(a.T[ss[i>>1]][i&1]);let good=true;for(let r=0;r<a.phases.length;r++){let z=cut2(a,ss,r);if(z.gain>0){let v=verify2(z.D,z.I);if(v.gap<z.gain)throw Error("cut overestimate "+JSON.stringify(v));wit.push({p:a.p,mask:a.mask,r,I:z.I,...v});good=false;break}}if(good)remain.push(a)}return {remain,wit};
})();
if(rf.remain.length!==1666||rf.wit.length!==195)throw Error("fractional census");
console.log("fractional",rf.wit.length,rf.remain.length,JSON.stringify(rf.wit[0]));
