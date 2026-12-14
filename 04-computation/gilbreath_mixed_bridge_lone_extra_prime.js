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
const Q=ps.reduce((a,p)=>a*p,1), events=[...new Set(O.flatMap((s,i)=>starts[i].flatMap(t=>[t,mod(t+s.at(-1),Q)])))].sort((a,b)=>a-b);

const extra=[29,31,37], B=255255, units=[];
for(let i=1;i<B;i++)if(ps.slice(0,6).every(p=>i%p))units.push(i);
const lo=events[0], N=events.length, base=new Uint8Array(N), chan=extra.map(p=>Array.from({length:N},()=>new Uint8Array(p)));
let l=-1,prev=-1,j=0,seen=0;
scan:for(let a=0;a<=Q+lo+B;a+=B)for(const r of units){
 const x=a+r;if(x%19===0||x%23===0)continue;
 if(l>=lo+Q)break scan;
 if(l>=lo){
  while(j+1<N&&l>=events[j+1])j++;
  base[j]=Math.max(base[j],x-l);
  const h=x-prev;
  for(let c=0;c<extra.length;c++){
   const z=chan[c][j], k=l%extra[c];if(h>z[k])z[k]=h;
  }
  seen++;
 }
 prev=l;l=x;
}
if(seen!==36495360||Math.max(...base)!==20)throw Error('bad wheel '+seen);
const H0=[],V0=O.flatMap((o,i)=>starts[i].map(x=>({x,end:x+o.at(-1),i})));
for(let c=-1;c<extra.length;c++){
 const p=extra[c]??1, M=Q*p;
 const V=V0.flatMap(({x,end,i})=>Array.from({length:p},(_,n)=>({x:x+n*Q,end:end+n*Q,i,k:n})).filter(v=>p===1||O[i].every(d=>(v.x+d)%p!==0)));
 function bridge(s,t){let n=Math.floor((s-lo)/Q), j=events.indexOf(s-n*Q);if(j<0)throw Error('start');
  let z=0;
  for(let g=0;s<t;g++){
   z=Math.max(z,base[j],c<0?0:chan[c][j][mod(-n*Q,p)]);
   if(++j===N){j=0;n++;}
   s=events[j]+n*Q;
   if(g>p*N+2||s>t)throw Error('end');
  }
  return z;
 }
 const E=[],dist=V.map((v,i)=>V.map((w,j)=>{
   const t=w.x+Math.ceil((v.end+1-w.x)/M)*M;
   const b=bridge(v.end,t),kind=(v.i>=6?2:0)+(w.i>=6?1:0);E.push({i,j,b,kind});return b;
 }));
 function depth(K){
  const vis=new Uint8Array(V.length), memo=new Uint16Array(V.length);let cyc=false,total=0,prev=new Int16Array(V.length).fill(-1);
  function dfs(i){if(vis[i]===2)return memo[i];if(vis[i]===1){cyc=true;return 0;}vis[i]=1;let val=1;for(let j=0;j<V.length;j++)if(dist[i][j]<=K){total++;const f=1+dfs(j);if(f>val){val=f;prev[i]=j;}}vis[i]=2;return memo[i]=val;}
  for(let i=0;i<V.length;i++)dfs(i);
  const d=Math.max(...memo),w=[];let a=memo.indexOf(d);
  for(let k=0;k<d&&!cyc;k++,a=prev[a])w.push(V[a]);
  return {K,arcs:total,count:cyc?'inf':d,w};
 }
 const min=[0,1,2,3].map(k=>Math.min(...E.filter(e=>e.kind===k).map(e=>e.b)));
 const range=[];for(let K=Math.min(...min)-1;K<=Math.max(...base)*2;K++){const v=depth(K);if(!range.length||v.arcs!==range.at(-1).arcs)range.push(v);if(v.count==='inf')break;}
 if(p===1&&(V.length!==16||range.map(x=>[x.K,x.arcs,x.count].join()).join(';')!=='17,0,1;18,17,4;20,256,inf'))throw Error('base control');
 const result={p,lifts:V.length,min,range,byType:O.map((_,i)=>V.filter(v=>v.i===i).length)};H0.push(result);
}
console.log(JSON.stringify(H0));
if(JSON.stringify(H0.map(x=>[x.p,x.lifts,x.range.map(e=>[e.K,e.arcs,e.count])]))!=="[[1,16,[[17,0,1],[18,17,4],[20,256,\"inf\"]]],[29,72,[[17,0,1],[18,2,2],[20,10,2],[21,255,8],[22,1702,32],[23,5184,\"inf\"]]],[31,74,[[17,0,1],[18,4,2],[20,17,2],[21,548,16],[22,1297,20],[23,5476,\"inf\"]]],[37,122,[[17,0,1],[18,2,2],[20,60,4],[21,651,11],[22,4033,44],[23,14884,\"inf\"]]]]")throw Error('unexpected single-prime census');
