// Exact bounded density-one four-state slice; integer score scale 1e6.
const r=(()=>{
let stats={T:0,masks:0,prior:0,tree:0},witnesses=[],all=[];
const N=240,S=70,lam=630929,scale=1000000;
for(let p=0;p<16384;p++){let q=p,T=[[0,0],[0,0],[0,0],[0,0]];for(let i=1;i<8;i++){T[i>>1][i&1]=q&3;q>>=2}if(T[1][0]!==1||T[1][1]!==1)continue;let R=new Set([1]);for(let z=0;z<4;z++)for(let i=0;i<4;i++)if(T[i].some(x=>R.has(x)))R.add(i);if(R.size<4)continue;let ss=[0];for(let i=1;i<N;i++)ss.push(T[ss[i>>1]][i&1]);if(new Set(ss).size<4)continue;
if(ss.findIndex(s=>s===2)>ss.findIndex(s=>s===3))continue;stats.T++;
let pairs=[],lcp=new Uint16Array(N+1);for(let i=N-1;i>=0;i--)for(let j=i+1;j<N;j++){let h=ss[i]===ss[j]?1+lcp[j+1]:0;lcp[j]=h;if(i<S&&j<S&&h)pairs.push([i,j,h])}
let good=true;for(let [i,j,h] of pairs)if((scale-lam)*j<lam*h){good=false;break}if(!good)continue;
for(let mask=2;mask<16;mask+=1){if(!(mask&2)||mask===15)continue;stats.masks++;let O=Array.from({length:4},(_,i)=>mask>>i&1),one=O;for(let i=0;i<120;i++)one=T.map(r=>one[r[0]]&one[r[1]]);let allphase=true;for(let i=0;i<12;i++){let z=T.map(r=>one[r[0]]&one[r[1]]);if(z.join()!=one.join()){allphase=false;break}one=z}if(!allphase)continue;let L=[0];for(let u=0;u<S;u++)L.push(one[ss[u]]?L[u]+1:0);if(ss.slice(0,S).some((s,u)=>one[s]&&u*(scale-lam)<lam))continue;
if(pairs.some(([i,j,h])=>(i+j)*(scale-lam)-(L[i]+L[j])*scale<lam*h))continue;stats.prior++;
let order=Array.from({length:S},(_,i)=>i).sort((a,b)=>{for(let j=0;j<N-Math.max(a,b);j++)if(ss[a+j]!==ss[b+j])return ss[a+j]-ss[b+j];return b-a}),H=order.slice(1).map((v,i)=>{let u=order[i],h=0;while(Math.max(u,v)+h<N&&ss[u+h]===ss[v+h])h++;return h});
function dp(a,b){if(a===b){let u=order[a];return {v:L[u]*scale-u*(scale-lam),sel:[u],edges:[]}}let k=a;for(let j=a+1;j<b;j++)if(H[j]<H[k])k=j;let x=dp(a,k),y=dp(k+1,b),z={v:x.v+y.v+lam*H[k],sel:x.sel.concat(y.sel),edges:[...x.edges,...y.edges,[x.sel[0],y.sel[0],H[k]]]};return [x,y,z].sort((a,b)=>b.v-a.v)[0]}
let w=dp(0,S-1);if(w.v>0){stats.tree++;witnesses.push({p,T,mask,w,run:w.sel.map(i=>L[i])})}else all.push({p,T,mask,w:w.v})}
}return {stats,witnesses,all};})();
if(r.stats.T!==65||r.stats.masks!==210||r.stats.prior!==69||r.stats.tree!==19||r.all.length!==50)throw Error("census");
console.log(JSON.stringify(r,null,2));