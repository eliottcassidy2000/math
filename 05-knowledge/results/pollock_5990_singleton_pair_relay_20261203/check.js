const assert=require("node:assert/strict");

const T=x=>(x*x*x-x)/6;
function rows(N,k=5,min=2){
 if(!k)return N===0?[[]]:[];
 const out=[];
 for(let v=min;k*T(v)<=N;v++)for(const tail of rows(N-T(v),k-1,v))out.push([v,...tail]);
 return out;
}
function pairs([a,b,c,d]){return [[[a,b],[c,d]],[[a,c],[b,d]],[[a,d],[b,c]]].flatMap(a=>[a,a.slice().reverse()]);}
const rm=(v,s)=>{const i=v.indexOf(s);return v.filter((_,j)=>j!==i);};
const ps=(a)=>a[0]+a[1];
function edges(A,B){
 let out=[],seen=new Set();
 for(const s of new Set(A))if(B.includes(s))for(const u of pairs(rm(A,s)))for(const v of pairs(rm(B,s))){
  if(ps(u[0])!==ps(v[0])||ps(u[1])===ps(v[1]))continue;
  const c={s,M:ps(u[0]),m:ps(u[1]),n:ps(v[1]),u,v};
  const key=JSON.stringify(c);if(!seen.has(key)){seen.add(key);out.push(c);}
 }
 return out;
}
const A=[13,14,20,21,24];
const p=rows(5990),q=rows(5991);

const start=[13,14,20,21,24];
const oldSum=5990;
function overlap(A,B){const b=B.slice();let n=0;for(const v of A){const j=b.indexOf(v);if(j>=0){n++;b.splice(j,1);}}return n;}
const prior=rows(5990).flatMap(B=>edges(start,B).map(e=>({B,e}))).filter(z=>z.e.s===20&&overlap(start,z.B)===1);
const same=(a,b)=>a[0]===b[0]&&a[1]===b[1];
function advance(l,h,opts){
 const F=new Map(), targets=rows(h);
 for(const z of l)for(const B of targets){
  if(opts.pure&&overlap(z.B,B)!==1)continue;
  for(const e of edges(z.B,B)){
   if((opts.handoff&&e.s===z.e.s)||(opts.relay&&!same(e.u[0],z.e.v[1]))||(opts.cap&&Math.abs(e.n-e.m)>opts.cap))continue;
   const k=JSON.stringify([B,e.s,e.v[1]]);
   if(!F.has(k))F.set(k,{B,e,prev:z});
  }
 }
 return [...F.values()];
}

function fast(l,h,pure){
 const by=new Map();
 for(const B of rows(h))for(const s of new Set(B))for(const v of pairs(rm(B,s))){
  const key=s+":"+ps(v[0]);if(!by.has(key))by.set(key,[]);
  by.get(key).push({B,v});
 }
 const F=new Map();
 for(const z of l)for(const s of new Set(z.B))if(s!==z.e.s)
 for(const u of pairs(rm(z.B,s)))if(same(u[0],z.e.v[1])){
  const M=ps(u[0]),m=ps(u[1]);
  for(const {B,v} of by.get(s+":"+M)||[]){
   const n=ps(v[1]);
   if(m===n||(pure&&overlap(z.B,B)!==1))continue;
   const k=JSON.stringify([B,s,v[1]]),e={s,M,m,n,u,v};
   if(!F.has(k))F.set(k,{B,e,prev:z});
  }
 }
 return [...F.values()];
}

assert.equal(p.length,39);assert.equal(q.length,30);
const priorA=[8,16,18,20,26];
const old=edges(priorA,start).find(e=>e.s===20&&e.M===34&&e.n===38);
assert.deepEqual(old.v[1],[14,24]);
assert.equal(advance([{B:start,e:old}],5990,{relay:true,handoff:true,pure:false}).length,0);
assert.equal(advance([{B:start,e:old}],5990,{relay:true,handoff:false,pure:true}).length,0);
const B=[6,15,19,20,26],C=[5,13,15,22,27];
assert.deepEqual([priorA,start,B,C].map(u=>u.reduce((a,v)=>a+T(v),0)),[5988,5989,5990,5991]);
assert.equal(overlap(start,B),1);assert.equal(overlap(B,C),1);
const e1=edges(start,B).find(e=>e.s===20&&e.M===34&&e.n===32);
const e2=edges(B,C).find(e=>e.s===15&&e.M===32&&e.n===35);
assert.ok(same(e1.v[1],e2.u[0]));
for(const pure of [true,false]){
 let l=prior,h=5990;
 const counts=[l.length];
 for(;h<(pure?6004:6200);h++){const next=fast(l,h+1,pure);counts.push(next.length);if(!next.length)break;l=next;}
 if(pure){assert.equal(h,6003);assert.deepEqual(counts,[6,4,1,1,2,5,5,4,4,6,4,8,1,1,0]);}
 else {assert.equal(h,6200);assert.equal(l.length,151);}
 console.log({pure,lastHeight:h,states:l.length});
}
let W="C";while(W.length<6000)W=[...W].map(c=>({C:"CA",A:"B",B:"CA"}[c])).join("");
const color=x=>W[T(x)-1];
const tag=(s,v)=>color(s)+";"+v.map(p=>p.map(color).join("")).join(";");
const from=[16,17,19,20,23],yes=[6,6,12,19,30],no=[2,7,19,19,28],s=19;
assert.deepEqual([from,yes,no].map(u=>u.reduce((a,v)=>a+T(v),0)),[5990,5991,5991]);
assert.equal(overlap(from,yes),1);assert.equal(overlap(from,no),1);
assert.equal(tag(s,[[16,20],[17,23]]),"C;AB;AB");
assert.equal(tag(s,[[6,30],[6,12]]),"C;CA;CC");
assert.equal(tag(s,[[19,28],[2,7]]),"C;CA;CC");
assert.ok(edges(from,yes).some(e=>e.s===19&&e.M===36&&e.n===18));
assert.equal(edges(from,no).length,0);
