"use strict";
// Default cap one billion; exact Number operations at this cap and smaller.
const scan=(C)=>{
 const F=x=>(x*x*x-x)/6; let B=2;while(2*F(B+1)+1<=C)B++;
 const V=Math.floor((C-429)/1604), q=new Int32Array(V+1), G=new Map;
 for(let v=1;v<=V;v++){const j=v>>1;q[v]=q[j]+(v&1)*Math.ceil(j/2);const h=1662*v-58*q[v]+427;if(h+2<=C&&v.toString(2).startsWith("1010"))G.set(h,v);}
 let charts=0,heightReads=0;const matches=new Map;
 for(const gap of [1,-1])for(let d=0;d<=B-2;d++){
 const norm=d*d-1-4*gap,D=Math.abs(norm), ds=[];
 for(let s=1;s*s<=D;s++)if(D%s===0){ds.push(s,-s);if(s*s!==D)ds.push(D/s,-D/s);}
 for(const Q of ds){const U=Q-3;
 if(Math.abs(U)>2*(B-2)||(U-d)%2)continue;
 const r=(d*d-(U+6)**2+8-4*gap)/(4*Q);
 if(!Number.isInteger(r))continue;
 const X=[(U-d)/2,(U+d)/2,r,U+r+4,0],e=[1,1,1,-1,-2],Y=X.map((x,i)=>x+e[i]),Z=X.concat(Y);
 if(new Set(Z).size!==10)continue;
 const mn=Math.min(...Z),mx=Math.max(...Z);
 if(mx-mn>B-2)continue;
 charts++;
 for(let t=2-mn;t<=B-mx;t++){
  const X1=(gap===1?X:Y).map(x=>x+t),H=2*X1.reduce((s,x)=>s+F(x),0)+1;
  if(H+2>C)break;
  heightReads++;const v=G.get(H);
  if(v!==undefined){const Y1=(gap===1?Y:X).map(y=>y+t);if(2*Y1.reduce((s,y)=>s+F(y),0)+1!==H+2)throw Error([d,Q,U,r,H]); const rec={H,v,X:X1,Y:Y1,d,Q,t,gap}; if(!matches.has(H))matches.set(H,[]);matches.get(H).push(rec);}
 }
 }
 }
 const sorted=[...matches.values()].sort((a,b)=>a[0].H-b[0].H);
 return {C,B,V,tournaments:G.size,charts,heightReads,unique:sorted.length,pairs:sorted.flat().length,first:sorted.slice(0,12),all:sorted};
};
const replay=(v,mask)=>{
 const transpose=(a,b)=>{if(a>b)return !transpose(b,a);let k=0;for(let x=0;x<a;x++)k+=5-x;k+=b-a-1;return ((mask>>k)&1)===0;};
 const opts=(K,beats,arc)=>{
   const full=(1<<K)-1,R=[];const orders=[[]];
   for(let t=1;t<=K;t++)for(const a of orders.filter(xs=>xs.length===t-1))for(let x=0;x<K;x++)if(!a.includes(x)&&(!a.length||arc(a.at(-1),x)))orders.push([...a,x]);
   for(const a of orders)for(const b of orders){if(a.length+b.length!==K)continue;let used=0;for(const z of a.concat(b))used|=1<<z;if(used!==full)continue;R.push([a.length?(beats[a.at(-1)]?2:1):0,b.length?(beats[b[0]]?1:2):0]);}
   return R;};
 const blocks=[...(2*v).toString(2).split("").map(b=>opts(1,[Number(b)],()=>false)),opts(6,[1,1,0,0,1,0],transpose),opts(1,[1],()=>false),opts(1,[0],()=>false)];
 let d=Array(9).fill(0); d[0]=1;
 for(const bank of blocks){const n=Array(9).fill(0);for(let b=0;b<3;b++)for(let a=0;a<3;a++)if(d[3*b+a])for(const [c,e] of bank)n[3*(c||b)+(a||e)]+=d[3*b+a];d=n;}
 return d[0]+d[1]+d[3]+d[4];
};
const cap=Number(process.argv[2]||1e9);
if(!Number.isSafeInteger(cap)||cap<1000||cap>1e9)throw Error("cap must be an integer from 1000 through 1e9");
const result=scan(cap);
const F=x=>(x*x*x-x)/6;
const moments=(list,k)=>list.reduce((s,x)=>s+x**k,0);
for(const {H,v,X,Y} of result.all.flat()){
 if(new Set([...X,...Y]).size!==10||Math.min(...X,...Y)<2||Math.max(...X,...Y)>result.B)throw Error("illegal indices");
 if([1,2].some(k=>moments(X,k)!==moments(Y,k)))throw Error("moment discrepancy");
 if(2*X.reduce((s,x)=>s+F(x),0)+1!==H||2*Y.reduce((s,x)=>s+F(x),0)+1!==H+2)throw Error("height discrepancy");
 if(replay(v,177)!==H||replay(v,181)!==H+2)throw Error("tournament discrepancy");
}
delete result.first;console.log(JSON.stringify(result,null,2));
