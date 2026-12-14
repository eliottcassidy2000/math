// Reproduce the prime-37 bridge test for the ten named depth-37 words.
// Half-coordinates; the first eight wheel primes are from the weighted scan:
// https://github.com/eliottcassidy2000/math/commit/8bfbcc3e671b76471be7a797f1a03b488e3b308f
const W=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"],ps=[3,5,7,11,13,17,19,23];
const mod=(a,p)=>((a%p)+p)%p;
const O=W.map(w=>{const s=[0];for(const d of w)s.push(s.at(-1)+1+(+d));return s;});
const starts=O.map(s=>{
 let r=[0],m=1;
 for(const p of ps){
  const bad=new Set(s.map(z=>mod(-z,p))),out=[];
  for(const x of r)for(let j=0;j<p;j++){const z=x+j*m;if(!bad.has(z%p))out.push(z);}
  r=out;m*=p;
 }return r;
});
const Q=ps.reduce((a,p)=>a*p,1);

const dual=(()=>{

const p=29,r=31,N=p*r,P=Q*N;
const inv=(x,q)=>{for(let k=1;k<q;k++)if(x*k%q===1)return k;throw Error("inverse")};
const ki=inv(Q%p,p),li=inv(Q%r,r),pr=inv(p,r);
const crt=(a,b)=>a+p*mod((b-a)*pr,r), Kp=x=>mod(-x*ki,p), Kr=x=>mod(-x*li,r);
const V=O.flatMap((o,i)=>starts[i].flatMap(x=>Array.from({length:N},(_,k)=>k).filter(k=>o.every(y=>(x+k*Q+y)%p&&(x+k*Q+y)%r)).map(k=>({i,X:x+k*Q,span:o.at(-1)}))));
const M=new Map;for(const v of V){const curr=M.get(v.X);if(!curr||v.span<curr.span)M.set(v.X,v);}
const H=[...M.values()].sort((a,b)=>a.X-b.X), cut=new Uint8Array(H.length), hist=Array(70).fill(0);
function emit(a,b,k){
 const s=k*Q, x=s+a,y=s+b;
 if(x%p===0||x%r===0||y%p===0||y%r===0)return;
 const d=b-a,z=mod(y,P);let l=0,h=H.length;
 while(l<h){const m=(l+h)>>1;if(H[m].X<z)l=m+1;else h=m;}
 if(d>cut[l%H.length])cut[l%H.length]=d;
 hist[d]++;
}
const C=255255, u=[];for(let i=1;i<C;i++)if(ps.slice(0,6).every(p=>i%p))u.push(i);
let ring=[], cnt=0;
for(let a=0;a<=Q;a+=C)for(const z of u){
 const x=a+z;if(x>Q+100)break;if(!(x%19)||!(x%23))continue;
 ring.push(x);if(ring.length>6)ring.shift();
 for(let n=0;n<=4;n++){
  const j=ring.length-n-2;if(j<0)continue;const w=ring[j], d=x-w;
  // Choose left endpoint in a complete period beginning with the unit 1.
  if(w>Q||d<18)continue;
  if(n===0){for(let k=0;k<N;k++)emit(w,x,k);}
  else if(n===1){const v=ring[j+1],A=Kp(v),B=Kr(v);for(let t=0;t<r;t++)emit(w,x,crt(A,t));for(let t=0;t<p;t++)if(t!==A)emit(w,x,crt(t,B));}
  else for(let c=0;c<2;c++){
    const v=ring[j+1+c], y=ring[j+2-c], a=Kp(v),b=Kr(y);
    if(n>=3&&(c===0?Kp(ring[j+3])!==a:Kr(ring[j+3])!==b))continue;
    if(n>=4&&(c===0?Kr(ring[j+4])!==b:Kp(ring[j+4])!==a))continue;
    emit(w,x,crt(a,b));
  }
 }
}
const rows=[];
for(let h=17;h<=Math.max(...cut);h++){
 const c=[...cut].map((v,i)=>v>h?i:-1).filter(i=>i>=0);
 if(!c.length){rows.push({h,max:"unbounded"});break;}
 let b=c[0], cap=0, witness=[], component=[];
 function finish(){
  const chain=[];component.sort((u,v)=>u.X+u.span-v.X-v.span);
  for(const v of component)if(!chain.length||v.X>chain.at(-1).X+chain.at(-1).span)chain.push(v);
  if(chain.length>cap){cap=chain.length;witness=chain;}
  component=[];
 }
 for(let step=0;step<H.length;step++){
  const i=(b+step)%H.length;
  if(step&&cut[i]>h)finish();
  component.push({...H[i],X:H[i].X+(i<b?P:0)});
 }
 finish();
 rows.push({h,max:cap,witness});
}
return{P,starts:H.length,labels:V.length, hist:hist.map((n,i)=>[i,n]).filter(z=>z[1]),rows,cut:[...cut]};

})();
if(dual.P!==100280245065||dual.starts!==216||dual.labels!==326)throw Error("31-wheel");
const before=(()=>{
const cut=dual.cut;

const p=29,r=31,P=Q*p*r;
const V=O.flatMap((o,i)=>starts[i].flatMap(x=>Array.from({length:p*r},(_,k)=>k).filter(k=>o.every(y=>(x+k*Q+y)%p&&(x+k*Q+y)%r)).map(k=>({i,X:x+k*Q,span:o.at(-1)}))));
const M=new Map;for(const v of V){const a=M.get(v.X)??[];a.push(v);M.set(v.X,a);}
const A=[...M].sort((a,b)=>a[0]-b[0]);
const out={};
for(let h=20;h<=22;h++){
const b=cut.findIndex(n=>n>h);let edges=[], cur=[];
for(let step=0;step<A.length;step++){
 const j=(b+step)%A.length;
 if(step&&cut[j]>h)cur=[];
 const lift=j<b?P:0;
 for(const u of cur)for(const v0 of A[j][1]){
  const v={...v0,X:v0.X+lift};if(v.X>u.X+u.span)edges.push([u,v]);
 }
 cur.push(...A[j][1].map(v=>({...v,X:v.X+lift})));
}
out[h]=edges;
}
return out;
})();
if([20,21,22].map(h=>before[h].length).join()!=="4,12,24")throw Error("base bridges");
const answer=(()=>{
const E=before[22],P=dual.P;
const B=255255, C=[3,5,7,11,13,17], U=[];
for(let x=1;x<B;x++)if(C.every(q=>x%q))U.push(x);
const edges=[], m=(x,p)=>((x%p)+p)%p;
let rejected=0;
for(const [u,v] of E){
 const S=u.X+u.span,T=v.X,H=[];
 for(let k=0;k<37;k++)if(O[u.i].every(y=>(u.X+k*P+y)%37)&&O[v.i].every(y=>(v.X+k*P+y)%37))H.push({k,rm:k*P%37,prev:S,max:0,n21:0,n22:0});
 if(!H.length)continue;
 for(let a=S-S%B;a<=T&&H.length;a+=B)for(const b of U){const x=a+b;if(x<=S)continue;if(x>T)break;
   if(!(x%19)||!(x%23)||!(x%29)||!(x%31))continue;
   for(let j=H.length-1;j>=0;j--){
    const z=H[j];if((x+z.rm)%37===0)continue;
    const d=x-z.prev;z.max=Math.max(z.max,d);if(d===21)z.n21++;if(d===22)z.n22++;z.prev=x;
    if(z.max>22){H.splice(j,1);rejected++;}
   }
   if(!H.length)break;
 }
 for(const z of H){
  if(z.prev!==T)throw Error("bad end");
  edges.push({i:u.i,j:v.i,x:m(u.X+z.k*P,P*37),y:m(v.X+z.k*P,P*37),seam:T-S,cap:z.max,n21:z.n21,n22:z.n22});
 }
}
return {edges,rejected};
})();
const Z=answer.edges, family=i=>i<6?"F":"T";
for(const h of [20,21,22]){
 const e=Z.filter(z=>z.cap<=h);
 if(e.some(a=>e.some(b=>a.y===b.x)))throw Error("composable bridges");
 const expo=h===20?0:h===21?6:10;if(e.length!==expo)throw Error("lift count");
 if(e.some(x=>x.n21+x.n22!==(family(x.i)===family(x.j)?27:3)))throw Error("long gap cost");
 console.log(2*h,e.map(z=>[family(z.i)+family(z.j),z.seam,z.n21,z.n22,z.x,z.y]));
}
if(answer.rejected!==34)throw Error("number of rejected phases");
