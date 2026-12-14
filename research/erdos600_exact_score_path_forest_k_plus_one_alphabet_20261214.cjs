// Exhaustive balanced exact-score checks for small promised systems.
function check(a,T,q) {
 const d=T.length-1, m=a.length;
 const C=1+Math.abs(T[d])+a.reduce((s,row)=>s+row[d],0);
 const A=a.map(row=>row.map((v,i)=>v+(i===d?C:0)));
 const K=T.map((v,i)=>v+(i===d?C*q:0));
 const paths=A.map(row=>[d,...row.flatMap((t,i)=>Array(t-(i===d?1:0)).fill(i)),d]);
 const P=paths.reduce((s,p)=>s+p.length,0), E=P-m, Q=q+K.reduce((a,b)=>a+b,0);
 const B=BigInt(2+4*P+2*K.reduce((a,b)=>a+Math.abs(b),0));
 const Z=Array.from({length:d+1},(_,i)=>B**BigInt(i+1));
 const target=BigInt(E)+K.reduce((s,v,i)=>s+2n*BigInt(v)*Z[i],0n);
 const expect=[];
 for(let i=0;i<2**m;i++){
  const s=a.map((_,j)=>(i>>j&1)?1:-1);
  if(s.reduce((x,y)=>x+y,0)===q&&T.every((t,l)=>t===s.reduce((z,v,j)=>z+v*a[j][l],0))) expect.push(s.join(","));
 }
 const hits=[], cur=[], start=[0], signs=Int8Array.from([-1,0,1]);for(const p of paths)start.push(start.at(-1)+p.length);
 // Enumerate in meet-in-the-middle halves of the *path set*. Every half lists
 // actual unit moves before any equal-sign assumption is used.
 function states(l,r){
  const z=[];
  function walk(j,sum,delta){
   if(j===start[r]){z.push({sum,delta,word:start.slice(l,r).map(i=>cur[i]).join(",")});return;}
   let c=l;while(j>=start[c+1])c++;
   const i=j-start[c], p=paths[c], deg=(i?Z[p[i-1]]:0n)+(i+1<p.length?Z[p[i+1]]:0n);
   for(const x of signs){cur[j]=x;walk(j+1,sum+x,delta+BigInt(x)*deg+(i?BigInt(x*cur[j-1]):0n));}
  }
  walk(start[l],0,0n);return z;
 }
 const mid=Math.floor(m/2), R=new Map();
 for(const o of states(mid,m)){const key=o.delta.toString();if(!R.has(key))R.set(key,[]);R.get(key).push(o);}
 for(const o of states(0,mid))for(const v of R.get((target-o.delta).toString())??[]){
  if(Math.abs(o.sum+v.sum)>Math.abs(Q))continue;
  // A matching score must leave every isolate at its extremal sign.
  if(o.sum+v.sum!==Q)throw Error("non-extremal balancing reservoir");
  hits.push([o.word,v.word].filter(Boolean).join(","));
 }
 if(expect.sort().join("|")!==hits.sort().join("|"))throw Error(JSON.stringify({a,T,q,expect,hits}));
}
let checked=0;
for(let a=0;a<=1;a++)for(let b=0;b<=1;b++)for(let t=-2;t<=2;t++){
 const qs=new Set();for(const x of [-1,1])for(const y of [-1,1])if(a*x+b*y===t)qs.add(x+y);
 if(qs.size>1)continue;
 check([[a],[b]],[t],[...qs][0]??0);checked++;
}
for(const X of [-1,1])for(const Y of [-1,1]){check([[1,0],[0,1]],[X,Y],X+Y);checked++;}
check([[1,1],[1,1]],[0,0],0);checked++;
console.log({checked});