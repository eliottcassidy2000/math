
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

function logBracket(N){let S=1n<<256n;function ln(a){let z=0n;for(let k=0;k<100;k++){let e=BigInt(2*k+1);z+=(2n*S)/(e*BigInt(a)**e)}// 100 rounding losses; omitted tail bounded by 2S/(201*a^201)*(1-1/a^2)^-1
let tail=(2n*S*BigInt(a*a))/(201n*BigInt(a)**201n*BigInt(a*a-1))+1n;return [z,z+100n+tail]}
let [l2,h2]=ln(3),[l3,h3]=ln(2);let a=1n,b=1n,c=2n,d=1n,Nn=BigInt(N);
while(b+d<=Nn){let p=a+c,q=b+d;if(p*h2<q*l3){a=p;b=q}else if(p*l2>q*h3){c=p;d=q}else throw Error('log interval insufficient')}
return {lo:[a,b],hi:[c,d]}}
function dinicBig(N){let G=Array.from({length:N},()=>[]);function edge(u,v,c){if(c<0n)throw Error('negative cap');let a={v,c,rev:G[v].length},b={v:u,c:0n,rev:G[u].length};G[u].push(a);G[v].push(b)}
function run(s,t){let flow=0n,level=new Int32Array(N),it=new Int32Array(N);for(;;){level.fill(-1);level[s]=0;let q=[s];for(let i=0;i<q.length;i++)for(let e of G[q[i]])if(e.c>0n&&level[e.v]<0){level[e.v]=level[q[i]]+1;q.push(e.v)}if(level[t]<0)return {flow,seen:level.map(x=>+(x>=0))};it.fill(0);function dfs(u,x){if(u===t)return x;for(;it[u]<G[u].length;it[u]++){let e=G[u][it[u]];if(e.c>0n&&level[e.v]===level[u]+1){let y=dfs(e.v,x<e.c?x:e.c);if(y){e.c-=y;G[e.v][e.rev].c+=y;return y}}}return 0n}for(let f;(f=dfs(s,1n<<100n));)flow+=f}}return {edge,run}}

function rankPhases(D,mask){let means=lim(D,mask),m=D.length,DD=D.concat([[m,m],[m+1,m+1]]),size=m+2,L=means.length;
let init=Array.from({length:size},(_,i)=>i===m?0:i===m+1?1:mask>>i&1),f=init.slice(),b=init.slice(),seen=new Map,states=[];
function step(c,rev){let tuples=DD.map(r=>[c[r[rev]],c[r[1-rev]]]);let keys=[...new Set(tuples.map(x=>x.join(',')))].sort((x,y)=>{let a=x.split(',').map(Number),b=y.split(',').map(Number);return a[0]-b[0]||a[1]-b[1]});return tuples.map(x=>keys.indexOf(x.join(',')))}
for(let k=0;;k++){let key=[k%L,...f,...b].join(',');if(seen.has(key)){let t=seen.get(key);return {DD,states:states.slice(t)}}seen.set(key,states.length);let p=means[k%L];states.push({k,f,b,p:{den:p.den,num:p.num.concat([0,p.den])}});f=step(f,0);b=step(b,1)}
}
function fractionalMatrices(D,mask){let {DD,states:S}=rankPhases(D,mask),m=DD.length,n=S.length,d=S[0].p.den,Q=1n,mat=[];
function frac(r,i,j,rev){let seen=new Map,B=0n,k=0;while(true){let st=S[r];let rank=rev?st.b:st.f;if(rank[i]===rank[j])return F(B+BigInt(rev?st.p.num[i]:d),1n<<BigInt(k));let key=[r,i,j].join();if(seen.has(key)){let [a,C]=seen.get(key),l=k-a,K=(1n<<BigInt(l))-1n;return F(C*K+(B-(C<<BigInt(l))),K<<BigInt(a))}seen.set(key,[k,B]);r=(r+n-1)%n;let a=DD[i][rev],b=DD[j][rev],rank2=rev?S[r].b:S[r].f,bit=+(rank2[a]===rank2[b]);B=2n*B+(bit?BigInt(rev?S[r].p.num[a]:d):0n);i=DD[i][rev^bit];j=DD[j][rev^bit];k++}}
for(let r=0;r<n;r++){let M=[0,1].map(rev=>Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>frac(r,i,j,rev))));for(let v of M.flat(2))Q=Q*v[1]/gcd(Q,v[1]);mat.push(M)}
if(Q>100000000n)throw Error('big Q');
return {states:S,Q:Number(Q),M:mat.map(M=>M.map(A=>A.map(row=>row.map(v=>Number(v[0]*(Q/v[1]))))))}
}
function fracBank(D,mask,U){let {states,Q,M}=fractionalMatrices(D,mask),s=stateTape(D,2*U+1),m=D.length;
for(let r=0;r<states.length;r++){let st=states[r],d=st.p.den*Q,nums=st.p.num.map(x=>x*Q),g=[0];for(let i=0;i<U;i++)g.push(g.at(-1)+nums[s[i]]);let [F2,F3]=M[r];
let P2=[],P3=[];function word2(u){return s.slice(u,u+U)}function word3(u){return s.slice(0,u).reverse()}
function enter(P,w,who,rev){let v=rev?st.b:st.f;P.push({w,who,key:w.map(i=>v[i]).join(''),cap:rev?w.reduce((a,x)=>a+nums[x],0):d*w.length})}
for(let u=1;u<U;u++){enter(P2,word2(u),u,0);enter(P3,word3(u),u,1)}
enter(P2,word2(0),0,0);enter(P2,Array(U).fill(m),0,0);enter(P2,Array(U).fill(m+1),0,0);enter(P3,Array(U).fill(m+1),0,1);
function match(a,b,rev){let A=rev?st.b:st.f,i=0,h=0;while(i<Math.min(a.length,b.length)&&A[a[i]]===A[b[i]]){h+=rev?nums[a[i]]:d;i++}if(i<Math.min(a.length,b.length))h+=(rev?F3:F2)[a[i]][b[i]];return h}
function dendro(P,rev){P.sort((a,b)=>a.key<b.key?-1:a.key>b.key?1:0);let nodes=P.map(x=>({dep:x.cap,anchor:x.who===0,leaf:x.who,children:[],parent:null,id:-1})),E=[];for(let i=1;i<P.length;i++)E.push([match(P[i-1].w,P[i].w,rev),i-1,i]);E.sort((a,b)=>b[0]-a[0]);let par=P.map((_,i)=>i),top=nodes.slice();function find(i){while(par[i]!==i){par[i]=par[par[i]];i=par[i]}return i}for(let [w,i,j] of E){i=find(i);j=find(j);if(i===j)continue;let a=top[i],b=top[j];if(w>a.dep||w>b.dep)throw Error('nonultra');let z={dep:w,anchor:a.anchor||b.anchor,leaf:0,children:[a,b],parent:null,id:-1};a.parent=b.parent=z;par[j]=i;top[i]=z;nodes.push(z)}let root=top[find(0)];let z={dep:0,anchor:root.anchor,leaf:0,children:[root],parent:null,id:-1};root.parent=z;return nodes}
let T2=dendro(P2,0),T3=dendro(P3,1),id=U+1;
for(let T of [T2,T3])for(let z of T)if(!z.anchor)z.id=id++;
let source=0,sink=U,G=dinicBig(id),tot=0n,br=logBracket(Math.max(1,g[U-1]+g.reduce((a,x)=>a+x,0))),[L3,scale]=br.lo;
for(let u=1;u<U;u++){let b=BigInt((U+u)*d)*scale;G.edge(source,u,b);tot+=b}
let INF=tot+1n;for(let [T,w] of [[T2,scale],[T3,L3]])for(let z of T)if(!z.anchor){G.edge(z.id,sink,BigInt(z.dep-z.parent.dep)*w);if(z.leaf)G.edge(z.leaf,z.id,INF);if(!z.parent.anchor)G.edge(z.id,z.parent.id,INF)}
let res=G.run(source,sink);if(tot-res.flow>0n){let pts=[];for(let u=1;u<U;u++)if(res.seen[u])pts.push(u);
function mst(pair,root){let n=pts.length,E=[];for(let i=0;i<n;i++){E.push([root(pts[i]),i,n]);for(let j=0;j<i;j++)E.push([pair(pts[i],pts[j]),i,j])}E.sort((a,b)=>b[0]-a[0]);let p=Array.from({length:n+1},(_,i)=>i),value=0;function find(i){while(p[i]!==i)i=p[i];return i}for(let [w,i,j] of E){i=find(i);j=find(j);if(i!==j){p[i]=j;value+=w}}return value}
let W2=mst((u,v)=>match(word2(u),word2(v),0),u=>Math.max(match(word2(u),word2(0),0),match(word2(u),Array(U).fill(m),0),match(word2(u),Array(U).fill(m+1),0))),W3=mst((u,v)=>match(word3(u),word3(v),1),u=>match(word3(u),Array(U).fill(m+1),1));
let A=pts.reduce((a,u)=>a+g[u],0)-W3,B=pts.reduce((a,u)=>a+d*u,0)+W2;
if(A<0||A===0&&B>0||BigInt(B)*scale>BigInt(A)*L3)return {r,phase:st.k,Q,d,pts,A,B,W2,W3,lo:br.lo.map(String),hi:br.hi.map(String)};
throw Error('unverified candidate '+JSON.stringify({D,mask,U,r,A,B,flow:String(tot-res.flow)}))}
}
return null}

let firstBank,omittedBank;
{let hist={},survives=[],tot=0,mt=0,allPeriodic=0;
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

firstBank=r;}
{function trulyMinimal(D,mask){let cl=D.map((_,i)=>mask>>i&1);for(let k=0;k<D.length;k++){let mp=new Map;cl=D.map((r,i)=>{let key=[cl[i],cl[r[0]],cl[r[1]]].join(',');if(!mp.has(key))mp.set(key,mp.size);return mp.get(key)});if(mp.size===D.length)return true}return false}
let m=5,omitted=0,periodic=0,negative=0,other={},r=[];
transitions(m,D=>{let s=stateTape(D,65),per=null;for(let mask=1;mask<(1<<m)-1;mask++){if(minimal(D,mask)||!trulyMinimal(D,mask))continue;omitted++;if(!per)per=periodsByD(D);if(per[mask]<Infinity){periodic++;continue}let v=lim(D,mask),bad=false;for(let p of v){let g=0;for(let u=1;u<=32;u++){g+=p.num[s[u-1]];if(g*Math.log2(3)<p.den*u-1e-8&&!exactSign(g,p.den*u)){negative++;bad=true;break}}if(bad)break}if(bad)continue;let w=test(D,mask,32);if(w)other[w.kind]=(other[w.kind]||0)+1;else r.push({D,mask})}});
console.log({omitted,periodic,negative,other,left:r.length});
for(let U of [32,128,512,2048]){let n=[],k=0;for(let c of r){if(U>128&&!lim(c.D,c.mask).some(p=>8*p.num[0]<7*p.den)){n.push(c);continue}let w=jointTest(c.D,c.mask,U);if(w){verify(c,{...w,U});k++}else n.push(c)}r=n;console.log({U,k,left:r.length})}
omittedBank=r;}
let full=firstBank.concat(omittedBank);if(full.length!==2850)throw Error("corrected whole-block count");
function stageFrac(C,U){let w=[],left=[];for(let c of C){let z=fracBank(c.D,c.mask,U);if(z)w.push({c,z});else left.push(c)}console.log({U,input:C.length,killed:w.length,left:left.length});return {w,left}}
let yes=full.filter(c=>lim(c.D,c.mask).every(p=>p.num[0]===p.den)),no=full.filter(c=>!lim(c.D,c.mask).every(p=>p.num[0]===p.den));
if(yes.length!==1895||no.length!==955)throw Error("density sectors");
let a=stageFrac(yes,128),b=stageFrac(no,128);if(a.left.length!==1666||b.left.length!==743)throw Error("exact frac128 census");
let cc=stageFrac(b.left,256);if(cc.left.length!==677)throw Error("exact frac256 census");
console.log({total:a.left.length+cc.left.length});
