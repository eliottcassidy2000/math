function census(n){
let pos=Array.from({length:n},()=>Array(n).fill(-1)),I=[],J=[];
for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){pos[i][j]=I.length;I.push(i);J.push(j);}
let m=I.length,N=1<<m,F=N-1,V=(1<<n)-1,mask=new Int32Array(N),rev=new Int32Array(N),rpos=I.map((x,b)=>pos[n-1-J[b]][n-1-x]);
for(let t=1;t<N;t++){let b=t&-t;rev[t]=rev[t^b] | 1<<rpos[31-Math.clz32(b)];}
mask.fill(-1);let sizes=[],rep=[],strong=[],R=new Int32Array(n),w=new Int32Array(n);
function visit(i,v,id){if(!v){let t=0;for(let b=0;b<m;b++)if(R[w[I[b]]]&(1<<w[J[b]]))t|=1<<b;
if(mask[t]===-1){mask[t]=id;sizes[id]++;}else if(mask[t]!==id)throw Error('class collision');return;}
let x=i? v&R[w[i-1]]:v;
for(;x;x&=x-1){let b=x&-x;w[i]=31-Math.clz32(b);visit(i+1,v^b,id);}}
for(let t=0;t<N;t++)if(mask[t]<0){let id=sizes.length;sizes.push(0);rep.push(t);for(let i=0;i<n;i++)R[i]=i<n-1?1<<(i+1):0;for(let b=0;b<m;b++)if(t>>b&1)R[I[b]]|=1<<J[b];else R[J[b]]|=1<<I[b];let s=true;for(let i=1;i<n;i++){let ok=true;const h=V^((1<<i)-1);for(let j=0;j<i;j++)if((R[j]&h)!==h){ok=false;break;}if(ok){s=false;break;}}strong.push(s);visit(0,V,id);}
let mate=rep.map(t=>mask[rev[t]]),gid=mate.map((j,i)=>Math.min(i,j)), nodes=gid.map((v,i)=>v===i?i:-1).filter(x=>x>=0),sym=Array(sizes.length).fill(0), adjacency=[new Map(),new Map()];
const key=(i,j)=>i<=j?i*sizes.length+j:j*sizes.length+i;
for(let t=0;t<N;t++){
let x=mask[t];if(t===rev[t])sym[x]++;if(t<(t^F)){let i=gid[x],j=gid[mask[t^F]],color=+(t!==rev[t]),k=key(i,j);if(!strong[i]&&!strong[j])throw Error('reducible edge');adjacency[color].set(k,(adjacency[color].get(k)||0)+1);}
}
let summary=adjacency.map((a,c)=>{let lines=0,loops=0,loopNodes=0,max=0,multip={},strongStrong=0,degree=Array(sizes.length).fill(0),graph=nodes.map(()=>[]),idx=new Map(nodes.map((x,i)=>[x,i])),examples={};
for(const [k,e] of a){let i=Math.floor(k/sizes.length),j=k%sizes.length;if(c&&e%2)throw Error('odd black support');if(!c&&(!sym[i]||!sym[j]))throw Error('bad blue');degree[i]+=e;degree[j]+=e;lines+=e;if(i===j){loops+=e;loopNodes++;}else{graph[idx.get(i)].push(idx.get(j));graph[idx.get(j)].push(idx.get(i));}if(e>max){max=e;examples.max=[rep[i],rep[j],sizes[i],sizes[j]];}if (strong[i]&&strong[j])strongStrong+=e;multip[e]=(multip[e]||0)+1;}
let seen=new Set(),components=[];for(let j=0;j<graph.length;j++)if(!seen.has(j)&&degree[nodes[j]]){let q=[j];seen.add(j);for(let z=0;z<q.length;z++)for(let b of graph[q[z]])if(!seen.has(b)){q.push(b);seen.add(b);}components.push(q.length);}
return {lines,loops,loopNodes,max,multip,strongStrong,componentSizes:components.sort((a,b)=>b-a),examples,degree};});
let mix={}, types={};for(let i of nodes){if((summary[0].degree[i]&1)!==+(mate[i]===i))throw Error('odd blue reduction');let x=(strong[i]?'S':'R')+':'+(summary[0].degree[i]?'B':'-')+(summary[1].degree[i]?'K':'-');types[x]=(types[x]||0)+1;}
let mixed=0;for(let k of adjacency[0].keys())if(adjacency[1].has(k))mixed++;
let parOdd=[],sch=0;for(let [k,e] of adjacency[0])if(e%2){let i=Math.floor(k/sizes.length),j=k%sizes.length;if(i!==j)parOdd.push([i,j]);}
let mergedG=Array.from({length:sizes.length},()=>[]);for(let a of adjacency)for(let k of a.keys()){let i=Math.floor(k/sizes.length),j=k%sizes.length;mergedG[i].push(j);mergedG[j].push(i);}
let seen=new Set(),comp=[];for(let i of nodes)if(!seen.has(i)){let q=[i];seen.add(i);for(let z=0;z<q.length;z++)for(let b of mergedG[q[z]])if(!seen.has(b)){q.push(b);seen.add(b);}comp.push(q.length);}
return {n,m,classes:sizes.length,strong:strong.filter(Boolean).length,merged:nodes.length,self:mate.filter((x,i)=>x===i).length,types,mixed,oddBlueOff:parOdd.length,comp:comp.sort((a,b)=>b-a),colors:summary.map(({degree,...a})=>a),
raw:{rep, sizes, strong,mate,nodes,sym,edges:adjacency.map(x=>Array.from(x))}};}
function blueOnly(n){
const m=(n-1)*(n-2)/2, z=n-1,p=Array.from({length:n},()=>[]),I=[],J=[],orbit=[];
for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){p[i][j]=I.length;I.push(i);J.push(j);}
let map=Array(m).fill(-1),s=0;for(let b=0;b<m;b++)if(map[b]<0){let c=p[z-J[b]][z-I[b]];orbit.push([I[b],J[b]]);map[b]=map[c]=s++;}
const N=1<<s,ids=new Int32Array(N).fill(-1),w=new Int32Array(n),r=new Int32Array(n),k=n>>1;
let reps=[],sz=[],strong=[],closed=[];let full=0;for(let i=0;i<k;i++)full|=(1<<i)|(1<<(z-i));if(n&1)w[k]=k;
function recur(a,unused,id){if(a==k){if(!(r[w[k-1]]&(1<<w[k])))return;let x=0;for(let b=0;b<s;b++){let [i,j]=orbit[b];if(r[w[i]]&(1<<w[j]))x|=1<<b;}
if(ids[x]<0){ids[x]=id;sz[id]++;if(!(x&(1<<map[p[0][z]])))closed[id]++;}else if(ids[x]!==id)throw Error('orbit error');return;}
for(let u=a?unused&r[w[a-1]]:unused;u;u&=u-1){let b=u&-u,j=31-Math.clz32(b);w[a]=j;w[z-a]=z-j;recur(a+1,unused^b^(1<<(z-j)),id);}}
for(let t=0;t<N;t++)if(ids[t]<0){let id=reps.length;reps.push(t);sz.push(0);closed.push(0);for(let i=0;i<n;i++)r[i]=i<z?1<<(i+1):0;for(let b=0;b<m;b++)if(t&(1<<map[b]))r[I[b]]|=1<<J[b];else r[J[b]]|=1<<I[b];let ok=true;for(let c=1;c<n;c++){let mask=((1<<n)-1)^((1<<c)-1),q=true;for(let i=0;i<c;i++)if((r[i]&mask)!==mask){q=false;break;}if(q){ok=false;break;}}strong.push(ok);recur(0,full,id);}
let es=new Map(), num=reps.length;function key(i,j){return (i<j?i*num+j:j*num+i);}for(let i=0;i<N/2;i++){let j=(N-1)^i,a=ids[i],b=ids[j],k=key(a,b);if(!strong[a]&&!strong[b])throw Error('cut');es.set(k,(es.get(k)||0)+1);}
let hist={},loop=0, graph=Array.from({length:num},()=>[]), odd=Array.from({length:num},()=>[]);for(let [k,v] of es){let a=Math.floor(k/num),b=k%num;hist[v]=(hist[v]||0)+1;if(a===b)loop+=v;else{graph[a].push(b);graph[b].push(a);if(v%2){odd[a].push(b);odd[b].push(a);}}}
function components(g){let seen=new Set(),cnt=[];for(let i=0;i<num;i++)if(!seen.has(i)){let q=[i];seen.add(i);for(let j=0;j<q.length;j++)for(let u of g[q[j]])if(!seen.has(u)){seen.add(u);q.push(u);}cnt.push(q.length);}return cnt.sort((a,b)=>b-a);}
if(sz.some(x=>x%2===0)||(!(n&1)&&closed.some(x=>x%2)))throw Error('parity');
return {n,tiles:N,classes:num,ss:strong.filter(Boolean).length,loop,hist,connected:components(graph),binary:components(odd),mirror:(()=>{if(!(n&1))return null;let d=0;for(let b=0;b<s;b++)if(orbit[b][0]+orbit[b][1]===z)d|=1<<b;let v=reps.map(t=>ids[t^d]);for(let t=0;t<N;t++)if(ids[t^d]!==v[ids[t]])throw Error('mirror fail');let dualLines=0,dualPairs=0;for(let [q,e] of es){let a=Math.floor(q/num),b=q%num;if(v[a]===b){if(n>=5&&(e&1))throw Error('fixed edge parity');dualLines+=e;dualPairs++;}}return {dualLines,dualPairs};})(), maxClosed:Math.max(...closed),openOnly:closed.filter(x=>!x).length,closedOnly:closed.filter((x,i)=>x===sz[i]).length};
}
for(let n=3;n<=8;n++){let {raw,...d}=census(n);console.log(JSON.stringify(d));if(process.argv.includes('--raw'))console.log(JSON.stringify(raw));}
for(let n=3;n<=10;n++)console.log(JSON.stringify(blueOnly(n)));