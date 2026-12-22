
function analyze(T,m,d){
 let n=m*d,reach=new Uint8Array(n),queue=[T[1]*d+1%d];reach[queue[0]]=1;
 function nxt(i,b){return T[2*Math.floor(i/d)+b]*d+(2*(i%d)+b)%d}
 for(let i=0;i<queue.length;i++)for(let b=0;b<2;b++){let j=nxt(queue[i],b);if(!reach[j]){reach[j]=1;queue.push(j)}}
 let deg=new Int16Array(n),dist=new Int16Array(n),rm=new Uint8Array(n),q=[];dist[queue[0]]=1;
 for(let i of queue)for(let b=0;b<2;b++)deg[nxt(i,b)]++;
 for(let i of queue)if(!deg[i])q.push(i);
 let D=0;for(let k=0;k<q.length;k++){let i=q[k];rm[i]=1;D=Math.max(D,dist[i]);for(let b=0;b<2;b++){let j=nxt(i,b);dist[j]=Math.max(dist[j],dist[i]+1);if(!--deg[j])q.push(j)}}
 let sets=Array.from({length:d},(_,r)=>queue.filter(i=>!rm[i]&&i%d===r).map(i=>Math.floor(i/d)));if(sets.some(a=>!a.length))throw Error("empty");
 let pairs=[],pairID=new Map;for(let s of sets)for(let i=0;i<s.length;i++)for(let j=i+1;j<s.length;j++){let a=Math.min(s[i],s[j]),b=Math.max(s[i],s[j]),key=a*m+b;if(!pairID.has(key)){pairID.set(key,pairs.length);pairs.push([a,b])}}
 const trans=pairs.map(([a,b])=>[0,1].map(k=>{let x=T[2*a+k],y=T[2*b+k];if(x===y)return -1;let id=pairID.get(Math.min(x,y)*m+Math.max(x,y));if(id===undefined)throw Error("not closed");return id}));
 let pd=new Int8Array(pairs.length),pdist=new Int8Array(pairs.length),prm=new Uint8Array(pairs.length),pqueue=[];for(let row of trans)for(let v of row)if(v>=0)pd[v]++;for(let i=0;i<pairs.length;i++)if(!pd[i])pqueue.push(i);
 for(let k=0;k<pqueue.length;k++){let i=pqueue[k];prm[i]=1;for(let v of trans[i])if(v>=0){pdist[v]=Math.max(pdist[v],pdist[i]+1);if(!--pd[v])pqueue.push(v)}}
 let es=Array.from({length:1<<m},(_,mask)=>{let e=0;for(let i=0;i<pairs.length;i++){let[a,b]=pairs[i];if(((mask>>a)^(mask>>b))&1){if(!prm[i])return -1;e=Math.max(e,pdist[i]+1)}}return e});
 return {sets,D,es,pairs,pdist:[...pdist],prm:[...prm]}
}
function state(T,n){let s=0;if(n===0)return s;let k=31-Math.clz32(n);for(let i=k;i>=0;i--)s=T[2*s+(n>>i&1)];return s}
function out(T,mask,n){return mask>>state(T,n)&1}
function suffix(T,s,j,e){for(let i=e-1;i>=0;i--)s=T[2*s+(j>>i&1)];return s}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}
function reduce(a,b){if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
function source(T,mask,d,e,chart){let r=d*(1<<e),word=Array.from({length:r},(_,n)=>mask>>suffix(T,chart.sets[n>>e][0],n&((1<<e)-1),e)&1),N=1<<(chart.D+e);
 // Last wrong index before safe bound; at safe bound periodic.
 let start=0;for(let n=0;n<N;n++)if(out(T,mask,n)!==word[n%r])start=n+1;
 let M=1n,C=0n,D=1n;for(let j=0;j<r;j++){let b=word[(start+j)%r];if(b){M*=3n;C=3n*C+D}D*=2n}
 let [p,q]=reduce(C,D-M);for(let n=start-1;n>=0;n--){if(out(T,mask,n)){[p,q]=reduce(2n*p-q,3n*q)}else p*=2n;}
 return {source:p+"/"+q,p,q,start,r,D:chart.D,e}
}
function checkPeriod(T,mask,r,m){let n=m*r,reach=new Uint8Array(n),q=[T[1]*r+1%r];reach[q[0]]=1;function nxt(i,b){return T[2*Math.floor(i/r)+b]*r+(2*(i%r)+b)%r}for(let i=0;i<q.length;i++)for(let b=0;b<2;b++){let j=nxt(q[i],b);if(!reach[j]){reach[j]=1;q.push(j)}}let deg=new Int32Array(n),rm=new Uint8Array(n),qq=[];for(let i of q)for(let b=0;b<2;b++)deg[nxt(i,b)]++;for(let i of q)if(!deg[i])qq.push(i);for(let k=0;k<qq.length;k++){let i=qq[k];rm[i]=1;for(let b=0;b<2;b++){let j=nxt(i,b);if(!--deg[j])qq.push(j)}}let a=new Int8Array(r).fill(-1);for(let i of q)if(!rm[i]){let j=i%r,b=mask>>Math.floor(i/r)&1;if(a[j]>=0&&a[j]!==b)return false;a[j]=b}return true}

function* tables(m){let T=[0];function* go(max){let i=T.length;if(i===2*m){if(max===m-1)yield T.slice();return}if((i>>1)>max)return;for(let x=0;x<=Math.min(max+1,m-1);x++){T.push(x);yield* go(Math.max(max,x));T.pop()}}yield* go(0)}
function censusCanon(m){let count=0,periodic=0,hist={},es={},pos={},sources=new Set,examples={},maxStart=0,maxN=0,maxE=0,checks=0;for(let T of tables(m)){count++;let charts=[];for(let d=1;d<=m;d+=2)charts.push({d,C:analyze(T,m,d)});
for(let mask=0;mask<1<<m;mask++){let best=null;for(let {d,C} of charts){let e=C.es[mask];if(e>=0&&(!best||d*(1<<e)<best.r))best={d,e,C,r:d*(1<<e)}}
if(!best)continue;let {d,e,C}=best;if(e>m-1)throw Error("state merge");let z=source(T,mask,d,e,C);periodic++;hist[z.r]=(hist[z.r]||0)+1;es[e]=(es[e]||0)+1;maxStart=Math.max(maxStart,z.start);maxN=Math.max(maxN,1<<(C.D+e));maxE=Math.max(maxE,e);sources.add(z.source);
if(z.p>0n&&z.q===1n){let k=String(z.p);pos[k]=(pos[k]||0)+1;if(!examples[k]){examples[k]={T:[...T],mask,start:z.start,r:z.r};let a=z.p;for(let n=0;n<256;n++){let b=Number(a&1n);if(b!==out(T,mask,n))throw Error("integer verify");a=b?(3n*a+1n)/2n:a/2n}}}
if(count%257===0){if(!checkPeriod(T,mask,z.r,m))throw Error("period false");checks++;}
}}return {m,canonicalTransitionTables:count,canonicalTables:count*(1<<m),periodic,hist,es,maxStart,maxN,maxE,sources:sources.size,pos,examples,checks}}
for(let m=2;m<=6;m++){let a=censusCanon(m);if(m>=3&&Object.keys(a.pos).map(BigInt).reduce((x,y)=>x>y?x:y)!==(1n<<BigInt(2**(m-2)+1)))throw Error("sharp max");if(m>=3&&Object.keys(a.pos).length!==({3:4,4:9,5:27,6:88})[m])throw Error("count");console.log(a)}