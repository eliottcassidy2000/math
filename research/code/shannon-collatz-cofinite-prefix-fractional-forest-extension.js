// Append to shannon-collatz-five-state-corrected-exact-weighted-fractional-forest.js.
// Uses its exact rational/flow primitives.

function rankPhases(D,mask){let means=lim(D,mask),m=D.length,DD=D.concat([[m,m],[m+1,m+1]]),size=m+2,L=means.length;
let init=Array.from({length:size},(_,i)=>i===m?0:i===m+1?1:mask>>i&1),f=init.slice(),b=init.slice(),seen=new Map,states=[];
function step(c,rev){let tuples=DD.map(r=>[c[r[rev]],c[r[1-rev]]]);let keys=[...new Set(tuples.map(x=>x.join(',')))].sort((x,y)=>{let a=x.split(',').map(Number),b=y.split(',').map(Number);return a[0]-b[0]||a[1]-b[1]});return tuples.map(x=>keys.indexOf(x.join(',')))}
for(let k=0;;k++){let key=[k%L,...f,...b].join(',');if(seen.has(key)){let t=seen.get(key);return {DD,states:states.slice(t)}}seen.set(key,states.length);let p=means[k%L];states.push({k,f,b,p:{den:p.den,num:p.num.concat([0,p.den])}});f=step(f,0);b=step(b,1)}
}

function relaxedMatrices(D,mask){let {DD,states:S}=rankPhases(D,mask),m=DD.length,n=S.length,d=S[0].p.den,Q=1n,mat=[];
function equal(r,i,j,rev){return (rev?S[r].b:S[r].f)[i]===(rev?S[r].b:S[r].f)[j]}
function cofinite(r,i,j,rev){let seen=new Set;while(true){if(equal(r,i,j,rev))return true;let key=[r,i,j].join();if(seen.has(key))return true;seen.add(key);r=(r+n-1)%n;if(!equal(r,DD[i][1-rev],DD[j][1-rev],rev))return false;i=DD[i][rev];j=DD[j][rev]}}
function frac(r,i,j,rev,rel){let seen=new Map,B=0n,k=0;while(true){let st=S[r];if(rel?cofinite(r,i,j,rev):equal(r,i,j,rev))return F(B+BigInt(rev?st.p.num[i]:d),1n<<BigInt(k));let key=[r,i,j,rel].join();if(seen.has(key)){let [a,C]=seen.get(key),l=k-a,K=(1n<<BigInt(l))-1n;return F(C*K+(B-(C<<BigInt(l))),K<<BigInt(a))}seen.set(key,[k,B]);r=(r+n-1)%n;let a=DD[i][rev],b=DD[j][rev],bit=+(rel?cofinite(r,a,b,rev):equal(r,a,b,rev));B=2n*B+(bit?BigInt(rev?S[r].p.num[a]:d):0n);i=DD[i][rev^bit];j=DD[j][rev^bit];if(bit)rel=false;k++}}
let E=[];
for(let r=0;r<n;r++){let M=[0,1].map(rev=>[false,true].map(rel=>Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>frac(r,i,j,rev,rel)))));for(let v of M.flat(3))Q=Q*v[1]/gcd(Q,v[1]);mat.push(M);E.push([0,1].map(rev=>Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>cofinite(r,i,j,rev)))))}
if(Q>100000000n)throw Error('big Q');
return {states:S,Q:Number(Q),M:mat.map(M=>M.map(B=>B.map(A=>A.map(row=>row.map(v=>Number(v[0]*(Q/v[1]))))))),E}
}
function relaxedBank(D,mask,U){let {states,Q,M,E}=relaxedMatrices(D,mask),s=stateTape(D,2*U+1),m=D.length;
for(let r=0;r<states.length;r++){let st=states[r],d=st.p.den*Q,nums=st.p.num.map(x=>x*Q),g=[0];for(let i=0;i<U;i++)g.push(g.at(-1)+nums[s[i]]);let [[F2,R2],[F3,R3]]=M[r],EE=E[r];
let P2=[],P3=[];function word2(u){return s.slice(u,u+U)}function word3(u){return s.slice(0,u).reverse()}
function enter(P,w,who,rev){let v=rev?st.b:st.f;P.push({w,who,key:w.map(i=>v[i]).join(''),cap:rev?w.reduce((a,x)=>a+nums[x],0):d*w.length})}
for(let u=1;u<U;u++){enter(P2,word2(u),u,0);enter(P3,word3(u),u,1)}
enter(P2,word2(0),0,0);enter(P2,Array(U).fill(m),0,0);enter(P2,Array(U).fill(m+1),0,0);enter(P3,Array(U).fill(m+1),0,1);
function match(a,b,rev){let A=rev?st.b:st.f,i=0,h=0;if(!a.length||!b.length)return 0;if(!EE[rev][a[0]][b[0]])return (rev?R3:R2)[a[0]][b[0]];h+=rev?nums[a[0]]:d;i=1;while(i<Math.min(a.length,b.length)&&A[a[i]]===A[b[i]]){h+=rev?nums[a[i]]:d;i++}if(i<Math.min(a.length,b.length))h+=(rev?F3:F2)[a[i]][b[i]];return h}
function dendro(P,rev){P.sort((a,b)=>a.key<b.key?-1:a.key>b.key?1:0);let nodes=P.map(x=>({dep:x.cap,anchor:x.who===0,leaf:x.who,children:[],parent:null,id:-1})),E=[];for(let i=1;i<P.length;i++)for(let j=0;j<i;j++)E.push([match(P[j].w,P[i].w,rev),j,i]);E.sort((a,b)=>b[0]-a[0]);let par=P.map((_,i)=>i),top=nodes.slice();function find(i){while(par[i]!==i){par[i]=par[par[i]];i=par[i]}return i}for(let [w,i,j] of E){i=find(i);j=find(j);if(i===j)continue;let a=top[i],b=top[j];if(w>a.dep||w>b.dep)throw Error('nonultra');let z={dep:w,anchor:a.anchor||b.anchor,leaf:0,children:[a,b],parent:null,id:-1};a.parent=b.parent=z;par[j]=i;top[i]=z;nodes.push(z)}let root=top[find(0)];let z={dep:0,anchor:root.anchor,leaf:0,children:[root],parent:null,id:-1};root.parent=z;return nodes}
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

let remaining=a.left.concat(cc.left),cofiniteWitnesses=[],cofiniteUntested=[];for(let c of remaining){let T=relaxedMatrices(c.D,c.mask);let improvement=T.M.some(M=>M.some(P=>P[1].some((row,i)=>row.some((x,j)=>x>P[0][i][j]))));if(improvement){let z=relaxedBank(c.D,c.mask,128);if(z)cofiniteWitnesses.push({c,z});else cofiniteUntested.push(c)}}let one=cofiniteWitnesses.filter(({c})=>lim(c.D,c.mask).every(p=>p.num[0]===p.den)).length;console.log({newWitnesses:cofiniteWitnesses.length,densityOne:one,other:cofiniteWitnesses.length-one,improvedButOpen:cofiniteUntested.length,remaining:remaining.length-cofiniteWitnesses.length});if(cofiniteWitnesses.length!==38||one!==32||cofiniteUntested.length!==1)throw Error('cofinite census');
