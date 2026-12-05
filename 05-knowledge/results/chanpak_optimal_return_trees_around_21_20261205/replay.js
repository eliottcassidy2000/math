
const N=8, pc=Array(1<<N).fill(0);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
function raw(a,ord=a.map((_,i)=>i)){let b=0,k=0;for(let j=1;j<ord.length;j++)for(let i=0;i<j;i++,k++)b|=((a[ord[j]]>>ord[i]&1)<<k);return b;}
function dec(n,b){let a=Array(n).fill(0),k=0;for(let j=1;j<n;j++)for(let i=0;i<j;i++,k++){if((b>>k)&1)a[j]|=1<<i;else a[i]|=1<<j;}return a;}
const memo=Array.from({length:N+1},()=>new Map());
function can(a){let n=a.length, rr=raw(a), m=memo[n], got=m.get(rr);if(got!==undefined)return got;
function rec(c){
 for(;;){let masks=c.map(z=>z.reduce((x,i)=>x|1<<i,0)), d=[];
 for(let z of c){if(z.length<2){d.push(z);continue;}let M=new Map;for(let v of z){let w=0;for(let b of masks)w=w*9+pc[a[v]&b];if(!M.has(w))M.set(w,[]);M.get(w).push(v);}for(let k of [...M.keys()].sort((x,y)=>x-y))d.push(M.get(k));}
 if(d.length===c.length)break;c=d;
 }
 let j=c.findIndex(z=>z.length>1);if(j<0)return raw(a,c.flat());let best=Infinity;
 for(let v of c[j]) best=Math.min(best,rec(c.slice(0,j).concat([[v],c[j].filter(u=>u!==v)],c.slice(j+1))));return best;
}
let best=rec([a.map((_,i)=>i)]);m.set(rr,best);return best;}
function hp(a){let n=a.length,S=1<<n,dp=new Uint32Array(n*S);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let s=1;s<S;s++)for(let i=0;i<n;i++){let v=dp[s*n+i];if(v)for(let z=a[i]&~s;z;z&=z-1){let b=z&-z;dp[(s|b)*n+31-Math.clz32(b)]+=v;}}let r=0;for(let i=0;i<n;i++)r+=dp[(S-1)*n+i];return r;}
function add(a,s){let n=a.length,b=a.slice();for(let i=0;i<n;i++)if(!(s>>i&1))b[i]|=1<<n;return b.concat(s);}
function del(a,p){return a.filter((_,i)=>i!==p).map(r=>(r&((1<<p)-1))|((r>>(p+1))<<p));}
function flip(a,i,j){let b=a.slice();b[i]^=1<<j;b[j]^=1<<i;return b;}
const A=Array.from({length:N+1},()=>new Map()), B=new Map();
A[1].set(0,{n:1,h:1,c:0,a:[0]});
for(let n=2;n<=N;n++)for(let o of A[n-1].values())for(let s=0;s<1<<(n-1);s++){let b=can(add(o.a,s));if(!A[n].has(b)){let a=dec(n,b),h=hp(a);A[n].set(b,{n,h,c:b,a});}}
for(let n=1;n<=N;n++)for(let o of A[n].values()){if(!B.has(o.h))B.set(o.h,[]);B.get(o.h).push(o);}
function moves(o){const res=[];function out(a,tag){let q=A[a.length].get(can(a));res.push([q,tag]);}
 let {a,n}=o;for(let i=0;i<n;i++){if(n>1)out(del(a,i),["D",i]);for(let j=i+1;j<n;j++)out(flip(a,i,j),["F",i,j]);}
 if(n<N)for(let s=0;s<1<<n;s++)out(add(a,s),["A",s]);return res;}

const all=A.flatMap(x=>[...x.values()]);all.forEach((o,i)=>o.id=i);
const adj=all.map(o=>{let m=new Map();for(let [q,t] of moves(o))if(q!==o&&!m.has(q.id))m.set(q.id,t);return [...m];});
const S=A[6].get(can([14,60,56,48,33,1]));
const h19a=A[6].get(can(flip([14,60,56,48,33,1],0,2))),h19b=A[6].get(can(flip([14,60,56,48,33,1],3,4)));
function breadth(root,lo,hi){let p=new Int32Array(all.length).fill(-2),d=new Int32Array(all.length).fill(-1);p[root.id]=-1;d[root.id]=0;let q=[root.id];for(let i=0;i<q.length;i++){let u=q[i];for(let [id] of adj[u])if(p[id]===-2&&all[id].h>=lo&&all[id].h<=hi){p[id]=u;d[id]=d[u]+1;q.push(id);}}return {p,d,q};}
function route(result,id){let r=[];while(id>=0){let z=all[id],prev=result.p[id];r.push({h:z.h,n:z.n,c:z.c,a:z.a,id,t:prev>=0?adj[prev].find(([j])=>j===id)[1]:null});id=prev;}return r.reverse();}
function choices(h){const a=B.get(h);return a?.filter(v=>v.n===a[0].n)??[];}
function mirror(root,side,max=609){let records={},memo=new Map;
for(let h=side==="above"?23:19;side==="above"?h<=max:h>=1;h+=(side==="above"?2:-2)){let targets=choices(h);if(!targets.length)continue;for(let barrier=h;side==="above"?barrier<=661:barrier>=1;barrier+=(side==="above"?2:-2)){if(!memo.has(barrier))memo.set(barrier,breadth(root,side==="above"?23:barrier,side==="above"?barrier:19));let obj=memo.get(barrier),count=targets.filter(x=>obj.d[x.id]>=0);if(count.length){let v=count.sort((x,y)=>obj.d[x.id]-obj.d[y.id]||x.c-y.c)[0],u= B.get(h).filter(x=>obj.d[x.id]>=0).sort((x,y)=>obj.d[x.id]-obj.d[y.id]||x.n-y.n||x.c-y.c)[0];records[h]={h,barrier,len:obj.d[v.id],route:route(obj,v.id),any:[obj.d[u.id],u.n]};break;}}}
return records;}
function trie(rows){let data=[{parent:null,...Object.values(rows)[0].route[0],targets:[]}], next=new Map;
for(let z of Object.values(rows)){let p=0;for(let i=1;i<z.route.length;i++){let x=z.route[i],key=p+":"+x.id;if(!next.has(key)){next.set(key,data.length);data.push({parent:p,...x,targets:[]});}p=next.get(key);}data[p].targets.push(z.h);}
return data;}

const upper=mirror(S,"above"), lower=mirror(h19a,"below");
const T=[trie(upper),trie(lower)];
if(T[0].length!==321||T[1].length!==11||Object.keys(upper).length!==294||Object.keys(lower).length!==9)throw Error("unexpected atlas");
const csv=["tree,node,parent,height,order,canonical_code,rows,move_from_parent,target_floor_or_cap,optimal_distance,target"];
for(const [name,t,rows] of [["upper23",T[0],upper],["lower19",T[1],lower]])for(let i=0;i<t.length;i++){
  const o=t[i],v=o.targets.length?rows[o.h]:null;
  csv.push([name,i,o.parent??"",o.h,o.n,o.c,o.a.join(" "),o.t?.join(" ")??"",v?.barrier??"",v?.len??"",v?.h??""].join(","));
}
process.stdout.write(csv.join("\n")+"\n");
