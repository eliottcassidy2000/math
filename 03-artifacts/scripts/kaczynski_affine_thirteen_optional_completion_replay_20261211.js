const cores=[{"E":[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]],"B":[271,1077,2168,4681,8359,17103]},{"E":[[0,2],[3,1],[0,4],[4,5],[5,1],[4,5],[2,7],[7,3],[6,7],[8,3],[0,9],[9,6],[8,9],[6,10],[10,1],[2,11],[11,8],[10,11]],"B":[40,223,3393,5662,24925,98847,172352]},{"E":[[0,2],[3,1],[2,3],[5,1],[4,5],[0,6],[6,1],[6,7],[0,8],[8,4],[7,9],[9,3],[8,9],[4,10],[10,5],[2,11],[11,7],[10,11]],"B":[103,799,3237,5536,24592,98465,172062]},{"E":[[0,2],[3,1],[2,3],[0,4],[5,1],[0,6],[6,1],[6,7],[4,8],[8,5],[2,9],[9,7],[8,9],[4,10],[10,5],[7,11],[11,3],[10,11]],"B":[103,799,3233,5385,24607,98469,172200]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[9,5],[8,9],[2,10],[10,6],[4,11],[11,9],[10,11]],"B":[217,365,1543,6675,24615,100377,172042]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[4,9],[8,9],[2,10],[10,6],[9,11],[11,5],[10,11]],"B":[217,365,1543,6666,24615,100377,174090]},{"E":[[1,1],[3,0],[0,5],[5,2],[2,6],[0,7],[7,4],[6,7],[2,8],[8,3],[4,9],[9,1],[8,9],[4,10],[10,5],[6,11],[11,3],[10,11]],"B":[1,188,782,5484,24676,98334,172156]}];
function weightRows(){const C=(n,k)=>{if(k<0||k>n)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z};const K=Array.from({length:14},(_,j)=>Array.from({length:14},(_,w)=>Array.from({length:j+1},(_,r)=>(-1)**r*C(w,r)*C(13-w,j-r)).reduce((a,b)=>a+b,0)));let A=new Int16Array(14);A[0]=1;const out=[];function go(w,c,s,q){if(w===11){const d=s-11*c,e=q-110*c;let z=(e-22*d)/2,y=d-2*z,x=c-y-z;if(x<0||y<0||z<0||!Number.isInteger(z))return;A[11]=x;A[12]=y;A[13]=z;for(let j=0;j<=13;j++){let b=0;for(let l=0;l<=13;l++)b+=A[l]*K[j][l];if(b<0||b%32)return}out.push(Array.from(A).slice(5));return;}if(c<0||s<c*w||s>13*c||q<c*w*(w-1)||q>156*c)return;for(let i=0;i<=Math.min(c,w===5?3:c);i++){A[w]=i;go(w+1,c-i,s-w*i,q-w*(w-1)*i)}}go(5,31,208,1248);return out;}
function affineOptimal(cores){
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s};let out=[];
for(let id=0;id<cores.length;id++){
const {E,B}=cores[id],n=1+Math.max(...E.flat()),N=1<<B.length;let data=[],non=[],by={},loops=0;
for(let i=0;i<E.length;i++){let [a,b]=E[i];if(a===b)loops++;else{non.push(i);let k=[a,b].sort((a,b)=>a-b).join();(by[k]??=[]).push(i)}}
for(let x=0;x<N;x++){let w=0,used=0;B.forEach((b,i)=>{if(x>>i&1)w^=b});E.forEach(([u,v],i)=>{if(w>>i&1)used|=1<<u|1<<v});let p=used&-used,last=0;while(p!==last){last=p;E.forEach(([u,v],i)=>{let z=1<<u|1<<v;if((w>>i&1)&&(p&z))p|=z})}let lost=0;for(let i of non){let [u,v]=E[i];if(!(w>>i&1)&&(used>>u&1)&&(used>>v&1))lost|=1<<i}data.push({bad:p!==used,lost});}
let best=null;
for(let f=1;f<N;f++)for(let g=id===0?0:f+1;g<(id===0?1:N);g++){
if(id>0&&(f^g)<=g)continue;let W=[];for(let w=1;w<N;w++)if(!(pc(w&f)%2)&&!(pc(w&g)%2))W.push(w);if(W.some(w=>data[w].bad))continue;
let col=E.map((_,i)=>W.reduce((s,x,j)=>{let w=0;B.forEach((b,k)=>{if(x>>k&1)w^=b});return s|((w>>i&1)<<j)},0));
let live=0,act=0,mandatory=0,groups={};for(let i=0;i<E.length;i++)if(col[i]){
 const [u,v]=E[i];live|=1<<u|1<<v;act|=1<<i;if(u===v)mandatory|=1<<i;else (groups[[u,v].sort().join()]??=[]).push(i)
}
const groupList=Object.values(groups),done=new Set;
for(let a=1;a<N;a++){
let Q=W.filter(w=>pc(w&a)%2);if(Q.length!==16||done.has(Q+""))continue;done.add(Q+"");
const chart=W.reduce((s,w,j)=>s|((pc(w&a)%2)<<j),0);
const misses=E.map((_,i)=>Q.reduce((s,w,j)=>s|(((data[w].lost>>i)&1)<<j),0)),cache=new Map;
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)for(let k=j+1;k<16;k++){
let D=(1<<i)|(1<<j)|(1<<k);
function pick(r,omit){if(r<groupList.length){let v=groupList[r].filter(e=>(misses[e]&~D)===0);if(v.length)for(let e of v)pick(r+1,omit|1<<e);else pick(r+1,omit);return}
if(cache.has(omit))return;cache.set(omit,1);let cp=Array.from({length:n},()=>[]), S=[],L=[];
for(let e=0;e<E.length;e++)if(act>>e&1){let [u,v]=E[e],a=col[e],l=u===v?2:(omit>>e&1)?0:1;
let t=u;for(let z=0;z<l;z++){let q=cp.length;cp.push([]);L.push([t,q,a]);t=q}L.push([t,v,a]);}
for(let [u,v,a] of L){cp[u].push([v,a]);cp[v].push([u,a])}
for(let u=0;u<cp.length;u++)if(cp[u].length===2)S.push(u);
const base=2*(3*(pc(live)+cp.length-n)-L.length);
if(best&&base-2*(S.length>>1)>=best.cost)return;
const links=S.map((u,j)=>S.reduce((z,v,k)=>z|((j!==k&&(cp[u].some(([w])=>w===v)||(cp[u][0][1]^cp[v][0][1])===chart))?1<<k:0),0)),memo=new Map;
function match(X){if(!X)return [];if(memo.has(X))return memo.get(X);let i=31-Math.clz32(X&-X),Y=X&~(1<<i),best=match(Y);for(let o=Y&links[i];o;o&=o-1){let j=31-Math.clz32(o&-o),m=match(Y&~(1<<j));if(m.length+1>best.length)best=[[S[i],S[j]],...m];}memo.set(X,best);return best}
const A=match((1<<S.length)-1),cost=base-2*A.length;
if(!best||cost<best.cost)best={id,cost,base,matching:A,f,g,a,reads:Q.filter((_,i)=>!(D>>i&1)),active:act,stretched:E.flatMap((_,i)=>(act>>i&1)&&!(omit>>i&1)?[i]:[])};
}
pick(0,0);
}
}
}
out.push(best)
}
return out
}
const rows=weightRows(), A=affineOptimal(cores);
if(JSON.stringify(rows)!=='[[0,23,0,6,0,1,0,1,0],[0,24,0,3,0,4,0,0,0],[2,14,13,0,0,0,1,1,0],[3,12,12,3,0,0,0,0,1],[3,14,10,0,3,0,0,1,0]]')throw Error('enumerator table');
if(A.map(x=>x.cost).join()!=='68,70,68,68,76,68,68')throw Error('optional completion');
console.log(JSON.stringify({rows,A}));
