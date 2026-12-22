
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a}
function F(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
function add(a,b){return F(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}
function sub(a,b){return F(a[0]*b[1]-b[0]*a[1],a[1]*b[1])}
function mul(a,b){return F(a[0]*b[0],a[1]*b[1])}
function div(a,b){return F(a[0]*b[1],a[1]*b[0])}
function rref(A){A=A.map(r=>r.map(x=>Array.isArray(x)?x:F(x)));let m=A.length,n=A[0].length,piv=[],r=0;for(let j=0;j<n&&r<m;j++){let i=r;while(i<m&&!A[i][j][0])i++;if(i===m)continue;[A[i],A[r]]=[A[r],A[i]];let v=A[r][j];A[r]=A[r].map(x=>div(x,v));for(i=0;i<m;i++)if(i!==r&&A[i][j][0]){let c=A[i][j];A[i]=A[i].map((x,h)=>sub(x,mul(c,A[r][h])))}piv.push(j);r++}return [A,piv]}
function projection(D){let m=D.length,L=m===5?60:m===4?12:6;let B=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>BigInt(+(i===j))));for(let z=0;z<L;z++)B=B.map(row=>Array.from({length:m},(_,j)=>row.reduce((s,v,k)=>s+v*BigInt(+(D[k][0]===j)+ +(D[k][1]===j)),0n)));let C=B.map((row,i)=>row.map((x,j)=>x-(i===j?2n**BigInt(L):0n)));let [A,p]=rref(C),K=[];for(let j=0;j<m;j++)if(!p.includes(j)){let a=Array.from({length:m},(_,i)=>F(+(i===j)));for(let i=0;i<p.length;i++)a[p[i]]=F(-A[i][j][0],A[i][j][1]);K.push(a)}let I=p.map(j=>C.map(row=>F(row[j])));let all=K.concat(I);let [R,ps]=rref(Array.from({length:m},(_,i)=>all.map(a=>a[i]).concat(Array.from({length:m},(_,j)=>F(+(i===j))))));if(ps.length!==m)throw Error('split');let P=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>K.reduce((a,b,k)=>add(a,mul(b[i],R[k][m+j])),F(0))));let den=P.flat().reduce((a,b)=>a*b[1]/gcd(a,b[1]),1n),num=P.map(row=>row.map(x=>Number(x[0]*(den/x[1]))));return {den:Number(den),num,L}}
let cache=null,prev=null;function lim(D,mask){if(prev!==D){prev=D;cache=projection(D)}let {den,num,L}=cache;let v=num.map(row=>row.reduce((s,x,i)=>s+((mask>>i&1)?x:0),0)),out=[];for(let z=0;z<L;z++){out.push({den,num:v});v=D.map(r=>(v[r[0]]+v[r[1]])/2);if(v.join()===out[0].num.join())break}return out}
function transitions(m,cb){let D=Array.from({length:m},()=>[0,0]);function gen(k,h){if(k===2*m){if(h===m-1)cb(D.map(x=>x.slice()));return}if((k>>1)>h||h+2*m-k<m-1)return;for(let t=0;t<=Math.min(m-1,h+1);t++){D[k>>1][k&1]=t;gen(k+1,Math.max(h,t))}}gen(1,0)}
function minimal(D,mask){let cl=D.map((_,i)=>mask>>i&1);for(let k=0;k<D.length;k++){let mp=new Map;cl=D.map(r=>{let key=cl[r[0]]+','+cl[r[1]];if(!mp.has(key))mp.set(key,mp.size);return mp.get(key)});if(mp.size===D.length)return true}return false}
function canon(D,mask){let seq=[0],map=[0];for(let i=0;i<seq.length;i++)for(let t of D[seq[i]])if(map[t]===undefined){map[t]=seq.length;seq.push(t)}if(seq.length!==D.length)return null;return {D:seq.map(i=>D[i].map(x=>map[x])),mask:seq.reduce((a,x,i)=>a|((mask>>x&1)<<i),0)}}
function stateTape(D,L){let s=[0];for(let i=1;i<L;i++)s[i]=D[s[i>>1]][i&1];return s}
function exactSign(a,b){return 3n**BigInt(a) >= 2n**BigInt(b)}
function test(D,mask,U){let v=lim(D,mask),s=stateTape(D,2*U+1),m=D.length,L=v.length;
let cl=Array.from({length:m},(_,i)=>mask>>i&1),cc=cl.slice(),seen=new Map(),states=[];for(let k=0;;k++){let key=[k%L,...cl,...cc].join();if(seen.has(key)){states=states.slice(seen.get(key));break}seen.set(key,states.length);states.push({r:k%L,cl:cl.slice(),cc:cc.slice()});let mp=new Map(),d=D.map(r=>{let k=cl[r[0]]+','+cl[r[1]];if(!mp.has(k))mp.set(k,mp.size);return mp.get(k)});cc=D.map(r=>cc[r[0]]===cc[r[1]]?cc[r[0]]:2);cl=d}
for(let st of states){let p=v[st.r],n=p.num,d=p.den,g=[0];for(let i=0;i<U;i++)g.push(g.at(-1)+n[s[i]]);for(let u=1;u<=U;u++)if(g[u]*Math.log2(3)<d*u-1e-9&&!exactSign(g[u],d*u))return {kind:"negative",u,p};
let tape=s.map(x=>st.cl[x]),consts=s.map(x=>st.cc[x]);for(let u=0;u<U;u++)if(consts[u]<2){let t=1;while(t<U&&consts[u+t]===consts[u])t++;if(!exactSign(g[u],d*(u+t)))return {kind:"constant",u,t,p}};
for(let u=0;u<U;u++)for(let w=u+1;w<U;w++)if(tape[u]===tape[w]){let t=0;while(t<U&&tape[u+t]===tape[w+t])t++;if(g[u]*Math.log2(3)<d*(u+t)-1e-9&&g[w]*Math.log2(3)<d*(w+t)-1e-9&&!exactSign(g[u],d*(u+t))&&!exactSign(g[w],d*(w+t)))return {kind:"collision",u,w,t,p}
}
}return null}

function phaseStates(D,mask){let v=lim(D,mask),m=D.length,L=v.length,cl=Array.from({length:m},(_,i)=>mask>>i&1),cc=cl.slice(),seen=new Map(),states=[];for(let k=0;;k++){let key=[k%L,...cl,...cc].join();if(seen.has(key)){states=states.slice(seen.get(key));break}seen.set(key,states.length);states.push({p:v[k%L],r:k%L,cl:cl.slice(),cc:cc.slice()});let mp=new Map(),d=D.map(r=>{let k=cl[r[0]]+','+cl[r[1]];if(!mp.has(k))mp.set(k,mp.size);return mp.get(k)});cc=D.map(r=>cc[r[0]]===cc[r[1]]?cc[r[0]]:2);cl=d}let mp=new Map;for(let a of states)mp.set(JSON.stringify([a.p,a.cl,a.cc]),a);return [...mp.values()]}
function dinic(N){let G=Array.from({length:N},()=>[]);function edge(u,v,c){let a={v,c,rev:G[v].length},b={v:u,c:0,rev:G[u].length};G[u].push(a);G[v].push(b)}
function run(s,t){let flow=0,level=new Int32Array(N),it=new Int32Array(N);for(;;){level.fill(-1);level[s]=0;let q=[s];for(let i=0;i<q.length;i++)for(let e of G[q[i]])if(e.c>0&&level[e.v]<0){level[e.v]=level[q[i]]+1;q.push(e.v)}if(level[t]<0)return {flow,seen:level.map(x=>+(x>=0))};it.fill(0);function dfs(u,x){if(u===t)return x;for(;it[u]<G[u].length;it[u]++){let e=G[u][it[u]];if(e.c>0&&level[e.v]===level[u]+1){let y=dfs(e.v,Math.min(x,e.c));if(y){e.c-=y;G[e.v][e.rev].c+=y;return y}}}return 0}for(let f;(f=dfs(s,1e15));)flow+=f}}
return {edge,run}}
function jointTest(D,mask,U){let s=stateTape(D,2*U+1);
for(let st of phaseStates(D,mask)){let d=st.p.den,nums=st.p.num,tape=s.map(x=>st.cl[x]),classWeight=new Map;for(let i=0;i<D.length;i++)classWeight.set(st.cl[i],nums[i]);let id=U+1,clusters=[];function node(parent,place,w){return {parent,place,w,children:new Map(),vars:[],anchor:false,id:-1}}
let R2=node(null,2,0),R3=node(null,3,0),W2=[],W3=[];function enter(root,word,who,place){(place===2?W2:W3).push({word:word.join(''),who})}
for(let u=1;u<U;u++){enter(R2,tape.slice(u,u+U),u,2);enter(R3,tape.slice(0,u).reverse(),u,3)}enter(R2,tape.slice(0,U),0,2);for(let b of [0,1]){let j=st.cc.indexOf(b);if(j>=0){enter(R2,Array(U).fill(st.cl[j]),0,2);if(b===1)enter(R3,Array(U).fill(st.cl[j]),0,3)}}
function build(R,W,place){W.sort((a,b)=>a.word<b.word?-1:a.word>b.word?1:0);let stack=[R],last='';R.depth=0;for(let {word,who} of W){let h=0;while(h<word.length&&h<last.length&&word[h]===last[h])h++;let below=null;while(stack.at(-1).depth>h)below=stack.pop();let q=stack.at(-1);function weight(a,b){if(place===2)return (b-a)*d;let z=0;for(let i=a;i<b;i++)z+=classWeight.get(Number(word[i]));return z}if(q.depth<h){let z=node(q,place,weight(q.depth,h));z.depth=h;q.children.set(last[q.depth],z);below.parent=z;below.w-=z.w;z.children.set(last[h],below);q=z;stack.push(q)}if(h<word.length){let z=node(q,place,weight(h,word.length));z.depth=word.length;q.children.set(word[h],z);q=z;stack.push(q)}if(who===0)q.anchor=true;else q.vars.push(who);last=word}}
build(R2,W2,2);build(R3,W3,3);
function mark(q){for(let c of q.children.values()){mark(c);if(c.anchor)q.anchor=true}}mark(R2);mark(R3);
function make(q){if(!q.anchor&&q.parent){q.id=id++;clusters.push(q)}for(let c of q.children.values())make(c)}make(R2);make(R3);
let source=0,sink=U,network=dinic(id),tot=0,scale=1000000;
for(let u=1;u<U;u++){let b=(U+u)*d*scale;network.edge(source,u,b);tot+=b}
let INF=tot+1;function link(q){for(let u of q.vars)if(q.id>=0)network.edge(u,q.id,INF);if(q.id>=0){network.edge(q.id,sink,q.w*(q.place===2?scale:1584963));if(q.parent.id>=0)network.edge(q.id,q.parent.id,INF)}for(let c of q.children.values())link(c)}link(R2);link(R3);
let res=network.run(source,sink);if(tot-res.flow>0){let pts=[];for(let u=1;u<U;u++)if(res.seen[u])pts.push(u);let A=0,B=pts.reduce((a,u)=>a+(U+u)*d,0);for(let q of clusters)if(res.seen[q.id]){if(q.place===2)B-=q.w;else A+=q.w}
if(A<0||B>0&&3n**BigInt(A)<2n**BigInt(B))return {pts,A,B,p:st.p,r:st.r,flows:tot-res.flow}}
}return null}
function verify(c,W){let {D,mask}=c,U=W.U,st=phaseStates(D,mask).find(x=>x.r===W.r);if(!st)throw Error('phase absent');let d=st.p.den,s=stateTape(D,2*U+1),tape=s.map(x=>st.cl[x]),cons=s.map(x=>st.cc[x]),g=[0];for(let i=0;i<U;i++)g.push(g.at(-1)+st.p.num[s[i]]);let pts=[...new Set(W.pts.filter(x=>x>0))];if(!pts.length)throw Error('empty');
function t2(u,v){let t=0;while(t<U&&tape[u+t]===tape[v+t])t++;return d*t}
function t3(u,v){let t=0,sum=0;while(t<Math.min(u,v)&&tape[u-t-1]===tape[v-t-1]){sum+=st.p.num[s[u-t-1]];t++}return sum}
function r2(u){let m=t2(u,0),c=cons[u];if(c<2){let t=0;while(t<U&&cons[u+t]===c)t++;m=Math.max(m,d*t)}return m}
function r3(u){let t=0;while(t<u&&cons[u-t-1]===1)t++;return d*t}
function mst(pair,root){let n=pts.length,E=[];for(let i=0;i<n;i++){E.push([root(pts[i]),i,n]);for(let j=0;j<i;j++)E.push([pair(pts[i],pts[j]),i,j])}E.sort((a,b)=>b[0]-a[0]);let p=Array.from({length:n+1},(_,i)=>i),value=0;function find(i){while(p[i]!==i)i=p[i];return i}for(let [w,i,j] of E){i=find(i);j=find(j);if(i!==j){p[i]=j;value+=w}}return value}
let A=pts.reduce((a,x)=>a+g[x],0)-mst(t3,r3),B=d*pts.reduce((a,x)=>a+x,0)+mst(t2,r2);
if(!(A<0||3n**BigInt(A)<2n**BigInt(B)))throw Error('bad witness '+JSON.stringify({c,W,A,B}));return {A,B,margin:B-A*Math.log2(3)}
}function oddPairs(D,q){let m=D.length,N=m*q,start=D[0][1]*q+1%q,reach=new Uint8Array(N),deg=new Uint16Array(N),Q=[start],E=Array(N);reach[start]=1;for(let i=0;i<Q.length;i++){let z=Q[i],s=Math.floor(z/q),r=z%q;E[z]=D[s].map((t,b)=>t*q+(2*r+b)%q);for(let y of E[z]){deg[y]++;if(!reach[y]){reach[y]=1;Q.push(y)}}}let peel=Q.filter(x=>!deg[x]);for(let i=0;i<peel.length;i++)for(let y of E[peel[i]])if(--deg[y]===0)peel.push(y);let groups=Array.from({length:q},()=>[]);for(let z of Q)if(deg[z])groups[z%q].push(Math.floor(z/q));let pairs=new Set;for(let g of groups)for(let s of g)for(let t of g)if(s<t)pairs.add(s*m+t);return pairs}
function periodsByD(D){let m=D.length,ans=Array(1<<m).fill(Infinity);for(let q=1;q<=m;q+=2){let pairs=oddPairs(D,q);for(let a=0;a<=m*(m-1)/2;a++){let p=q*2**a;for(let mask=0;mask<1<<m;mask++)if(ans[mask]>p&&[...pairs].every(z=>(mask>>Math.floor(z/m)&1)===(mask>>(z%m)&1)))ans[mask]=p;let next=new Set;for(let z of pairs){let s=Math.floor(z/m),t=z%m;for(let b=0;b<2;b++){let x=D[s][b],y=D[t][b];if(x!==y)next.add(Math.min(x,y)*m+Math.max(x,y))}}let key=[...pairs].sort().join();if(key===[...next].sort().join())break;pairs=next}}
return ans}
let hist={},survives=[],tot=0,mt=0,allPeriodic=0;
function bump(k){hist[k]=(hist[k]||0)+1}
transitions(5,D=>{let s=stateTape(D,65);allPeriodic+=periodsByD(D).filter(p=>p<Infinity).length;for(let mask=1;mask<31;mask++){tot++;if(!minimal(D,mask)){bump('nonminimal');continue}mt++;let v=lim(D,mask);let bad=false;for(let p of v){let g=0;for(let u=1;u<=32;u++){g+=p.num[s[u-1]];if(g*Math.log2(3)<p.den*u-1e-8&&!exactSign(g,p.den*u)){bump('negative');bad=true;break}}if(bad)break}if(bad)continue;let a=test(D,mask,32);if(a)bump(a.kind);else survives.push({D,mask})}});
console.log({tot,mt,hist,allPeriodic,survives:survives.length});
if(survives.length!==18901||allPeriodic!==61004)throw Error('first census');
let r=survives;
function stage(U,select){let next=[],killed=0,seen=0;for(let c of r){if(!select(c)){next.push(c);continue}seen++;let w=jointTest(c.D,c.mask,U);if(w){verify(c,{...w,U});killed++}else next.push(c)}r=next;console.log({U,seen,killed,left:r.length})}
stage(32,()=>true);if(r.length!==4822)throw Error('32');
stage(128,()=>true);if(r.length!==2662)throw Error('128');
function low(c){return lim(c.D,c.mask).some(p=>8*p.num[0]<7*p.den)}
stage(512,low);stage(2048,low);if(r.length!==2647)throw Error('final');
let den1=0,non1=0,min={a:1,b:1};for(let c of r){let p=lim(c.D,c.mask);if(p.every(x=>x.num[0]===x.den))den1++;else non1++;for(let x of p){let a=x.num[0],b=x.den;if(a*min.b<min.a*b)min={a,b}}}
console.log({den1,non1,min});if(den1!==1861||non1!==786||min.a*34!==29*min.b)throw Error('density count');
