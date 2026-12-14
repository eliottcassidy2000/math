const P=[];
for(let p=2;p<=1100;p++) if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
function shapes(){
 const ps=P.filter(p=>3<=p&&p<=89), full=ps.map(p=>(1n<<BigInt(p))-1n);
 const bits=ps.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 const mask=ps.map(()=>1n), word=[0], count=[], out={56:[],57:[],58:[],59:[],60:[]};
 let nodes=0;
 function go(s,last){
  nodes++; const n=word.length;count[n]=(count[n]??0)+1;if(out[n])out[n].push(word.slice());
  if(n>=89)return;
  outer:for(let d=2;d<=14;d+=2){if(last!==null&&Math.abs(d-last)%3!==2)continue;const a=s+d,undo=[];
   for(let j=0;j<ps.length;j++){
    const u=mask[j]|bits[j][a%ps[j]];
    if(u===full[j]){for(let [k,v] of undo)mask[k]=v;continue outer;}
    if(u!==mask[j]){undo.push([j,mask[j]]);mask[j]=u;}
   }
   word.push(a);go(a,d);word.pop();for(let [j,v] of undo)mask[j]=v;
  }
 }
 go(0,null);
 if(nodes!==3051626||out[59].length!==18||out[60].length!==2||count.length!==61)throw Error("shape census");
 return out;
}



function haz(S,n,k,d,j){
 const G=S[n].map(w=>w.slice(1).map((x,i)=>(x-w[i])/2));
 let T=G.map(g=>g.map(x=>x&1));for(let l=0;l<d;l++)T=T.map(r=>r.slice(1).map((x,i)=>x^r[i]));
 const R=G.map(g=>{let H=g.slice(0,-1),edge=[],D=H.slice();while(D.length){edge.push(D.at(-1));D=D.slice(1).map((x,i)=>Math.abs(x-D[i]));}while(edge.length&&edge.at(-1)<2)edge.pop();let r=edge.reduce((r,x)=>Math.max(x,r-x),0),f=x=>edge.reduce((r,b)=>Math.abs(r-b),x),p=f(g.at(-1)),M=0;for(let a=1;a<g.at(-1);a++)if(r&&p<r&&f(a)>=r)M|=1<<a;return [+(r>0&&p>=r),M,p,r];});
 const F=new Map;T.forEach((r,i)=>{let z=r.slice(j,j+k).join('');if(!F.has(z))F.set(z,[]);F.get(z).push(i);});
 const pairs=[...F.values()].flatMap(f=>f.flatMap((a,i)=>f.slice(i+1).map(b=>[a,b])));
 return {G,T,R,pairs};
}

const S=shapes(), out={};
function advance(Q,b){return [Math.max(b,Q[0]-b),...Q.slice(1).map(x=>Math.abs(x-b))];}
function init(g){let H=g.slice(0,-1),V=[0,...Array.from({length:g.at(-1)},(_,i)=>i+1)],W=V;
 while(H.length){
  const q=H.at(-1);V=advance(V,q);if(q>=2)W=V;
  H=H.slice(1).map((x,i)=>Math.abs(x-H[i]));
 }return {g:g.at(-1),V,W};
}
function read(z){
 const {g,W}=z, R=W[0], p=W[g], b=+(R>0&&p>=R), M=R&&!b?W.slice(1,g).reduce((m,x,i)=>m|((x>=R)<<(i+1)),0):0;
 return [b,M];
}
function step(z,b){const V=advance(z.V,b);return {g:z.g,V,W:b>=2?V:z.W};}
function first(A,B,part,M){
 const Q=[[A,B,[]]], seen=new Set;
 for(let i=0;i<Q.length;i++){
  const [a,b,w]=Q[i], x=read(a),y=read(b);
  if(part<2?x[part]!==y[part]:x.join()!==y.join())return w;
  const q=[a.V,a.W,b.V,b.W].join('|');if(seen.has(q))continue;seen.add(q);
  for(let s=0;s<=M;s++)Q.push([step(a,s),step(b,s),[...w,s]]);
 }
 return null;
}

const pass=(g,y)=>{const a=[0,2*y];for(const x of g)a.push(a.at(-1)+2*x);
 return P.filter(p=>p<=a.length).every(p=>new Set(a.map(x=>x%p)).size<p);};

const {G,R,pairs}=haz(S,58,7,44,3), Z=G.map(init), L=G.map(g=>{let H=g.slice(0,-1),out=[];while(H.length){out.push(H[0]);H=H.slice(1).map((x,i)=>Math.abs(x-H[i]));}return out;});
const sum=a=>a.reduce((x,y)=>x+y,0), B=7+Math.max(...L.map(sum));

const S0=Array.from({length:171},(_,i)=>i), E=[[0,23,[0,1,4,5,6,7,15,17,28,31,32,37,38,39,40,43,44,46,47,48,49,52,53,58,59,60,61,64,65,66,69,72,73,75,78,79,80,81,84,87,88,89,90,93,94,96,99,103,104,105,106,109,110,115,116,117,118,121,122,124,125,128,129,132,133,134,135,136,137,138,141,142,146,147,150,153,156,159,160,161,163,166]],[1,24,[0,1,4,5,6,7,15,17,24,25,26,33,35,36,41,43,44,46,47,48,49,52,53,58,59,60,61,64,65,66,69,72,73,75,78,79,80,81,84,87,88,89,90,93,94,96,99,103,104,105,106,109,110,115,116,117,118,121,122,124,125,128,129,132,134,136,137,138,139,143,146,147,150,153,156,159,160,161,163,166]],[4,5,[165,166]],[7,18,[4,7,9,10,11,12,15,18,21,26,27,28,30,33,34,35,36,37,38,39,44,46,47,49,50,51,52,55,56,61,62,63,64,67,68,69,72,75,76,78,81,82,83,84,87,90,91,92,93,96,97,99,102,106,107,108,109,112,113,118,119,120,121,124,125,127,128,129,130,133,134,139,140,142,153,155,162,163,166,167,168,169]],[9,10,[165,166]],[11,16,[4,7,9,10,11,12,15,18,21,26,29,30,31,34,35,36,38,39,44,46,47,49,50,51,52,55,56,61,62,63,64,67,68,69,72,75,76,78,81,82,83,84,87,90,91,92,93,96,97,99,102,106,107,108,109,112,113,118,119,120,121,124,125,127,128,131,132,135,137,144,145,146,153,155,162,163,166,167,168,169]],[12,35,[4,7,9,10,11,12,17,18,23,26,28,29,30,32,36,37,38,39,41,46,48,49,50,51,54,57,59,61,62,63,64,67,68,69,70,72,73,75,78,79,80,81,84,89,91,97,101,104,106,107,108,110,115,118,121,123,124,125,127,129,132,135,136,137,138,139,140,144,145,146,159,161]],[14,48,[4,7,10,12,13,14,15,17,24,25,26,28,30,33,34,35,36,37,38,39,40,41,43,45,47,48,50,51,53,54,57,58,59,60,63,68,70,76,80,81,84,87,88,89,90,93,94,96,97,99,100,104,107,110,112,113,116,119,122,125,128,131,133,136,137,139,140,142,147,149,153,155]],[15,29,[4,7,9,10,11,12,13,14,21,23,24,25,26,28,30,35,38,39,42,46,47,48,49,52,53,54,56,57,60,61,64,65,67,68,69,70,72,73,75,76,87,88,90,91,93,94,96,97,99,101,102,103,104,106,108,111,114,115,118,119,121,122,123,124,126,127,130,131,132,134,136,137,139,140,143,144,145,147,148,150,155,156,159,162,167,168]],[17,67,[0,5,6,9,12,17,18,21,22,24,25,29,31,32,34,35,36,38,40,41,42,43,45,46,49,50,52,53,54,55,57,60,64,66,67,68,69,71,72,73,75,76,78,79,81,82,93,94,96,97,99,100,103,104,106,107,108,109,111,114,116,118,119,120,121,124,125,126,129,134,137,138,142,144,145,146,147,149,156,157,158,159,160,161,163,166]],[19,28,[15,17,21,23,28,31,32,34,35,37,41,44,47,50,53,56,58,59,62,65,68,69,70,72,73,75,76,78,81,82,83,84,87,92,94,100,104,105,108,111,112,113,114,117,119,120,122,123,125,127,129,130,131,132,133,134,135,136,137,138,142,144,145,146,153,155,156,157,158,160,163,166]],[22,51,[9,11,24,25,26,30,31,32,33,34,35,36,39,43,45,46,47,49,52,55,60,62,64,65,68,71,73,79,83,84,87,90,91,92,93,96,97,99,100,103,104,105,106,109,110,111,113,114,117,120,121,122,124,129,131,132,133,134,138,140,142,143,146,149,150,155,156,159,160,161,163,166]],[26,68,[0,5,6,9,12,15,18,22,23,24,25,28,29,37,41,44,46,47,49,50,51,52,56,58,59,61,63,64,65,67,69,72,75,76,78,79,90,91,93,94,96,99,103,105,106,107,109,112,113,116,117,118,121,122,124,125,128,130,131,132,133,137,138,141,142,143,144,145,146,148,151,156,158,162,164,165,167,168,170]],[33,45,[9,11,15,17,21,23,24,25,26,28,30,33,36,37,40,41,42,43,47,48,49,52,53,54,55,57,58,62,63,66,67,68,69,70,71,72,73,74,75,76,77,78,79,80,81,83,87,89,90,91,92,93,94,95,96,97,98,99,100,101,102,103,104,105,110,111,112,114,115,118,119,120,121,125,126,127,130,131,132,133,135,138,142,144,145,146,147,149,153,155,159,161]],[38,44,[9,11,15,17,21,23,24,25,26,28,30,33,36,37,40,41,42,43,47,49,50,52,53,55,56,57,58,62,63,66,67,68,69,70,71,72,73,74,75,76,77,78,79,80,81,83,87,89,90,91,92,93,94,95,96,97,98,99,100,101,102,103,104,105,110,111,112,115,116,118,119,121,122,125,126,127,130,131,132,133,135,138,142,144,145,146,147,149,153,155,159,161]],[55,57,[3,4]],[56,58,[3,4]]], ids=[0,23,1,24,4,5,7,18,9,10,11,16,12,35,14,48,15,29,17,67,19,28,22,51,26,68,33,45,38,44,55,57,56,58], index=new Map(ids.map((i,j)=>[i,j]));
const X=ids.map(i=>S0.map(t=>G[i][t/3|0]>>(t%3)&1));
const C=E.map(([a,b])=>[index.get(a),index.get(b)]), rows=E.map(x=>new Set(x[2]));
const T=[3,4,165,166], Avail=S0.filter(i=>!T.includes(i));
function check(K){
 for(const r of rows){let tally=0;for(const i of K)tally+=r.has(i);if(tally<2)return false;}
 const colors=new Int8Array(ids.length).fill(-1), decks=X.map(row=>{
   let u=0,v=0,w=0,q=0,r=0;for(const a of K)w=(w<<1)|row[a];
   for(let j=0;j<K.length;j++){const m=(1<<j)-1,c=(w&m)|((w>>(j+1))<<j);if(c<32)u|=1<<c;else if(c<64)v|=1<<(c-32);else if(c<96)q|=1<<(c-64);else r|=1<<(c-96);}
   return [u,v,q,r];
 });
 const A=Array.from({length:ids.length},()=>[]), add=(a,b,s)=>{A[a].push([b,s]);A[b].push([a,s]);};
 for(const [a,b] of C){if(decks[a].some((x,i)=>x&decks[b][i]))return false;add(a,b,1);}
 return true;

}

const Kernel={2:new Map,3:new Map,4:new Map};
const parity=x=>{x^=x>>2;x^=x>>1;x^=x>>4;return x&1;};
function add(o,m){let mask=0;for(let x=1;x<32;x++)if(o.every(a=>!parity(a&x)))mask|=1<<x;Kernel[m].set(mask,o);}
for(let u=1;u<32;u++)for(let v=u+1;v<32;v++){
 add([u,v],2);
 for(let w=v+1;w<32;w++)if(w!==(u^v))add([u,v,w],3);
}
for(let k=1;k<32;k++)Kernel[4].set(1<<k,null);
const found={}, hist={}, raw=[];
for(let i=1;i<171;i++)for(let j=i+1;j<171;j++){
 if(T.includes(i)||T.includes(j))continue;
 const Q=[...T,i,j].sort((a,b)=>a-b);if(!check(Q))continue;
 raw.push(Q);
 const W=X.map(row=>Q.reduce((w,c)=>2*w+row[c],0)), D=W.map(w=>[...new Set(Q.map((_,p)=>{const m=(1<<p)-1;return (w&m)|((w>>(p+1))<<p)}))]);
 let forbid=0;
 for(const [a,b] of C)for(const x of D[a])for(const y of D[b])forbid|=1<<(x^y);
 let m=5, f;
 for(let k=2;k<=4;k++){
  for(const [mask,o] of Kernel[k])if(!(mask&forbid)){m=k;f=o??mask;break;}
  if(m!==5)break;
 }
 hist[m]=(hist[m]??0)+1;found[m]??={Q,f,forbid};
}
if(raw.length!==8||hist[4]!==8||found[4].f!==131072)throw Error('affine rank'); console.log({raw:raw.length,hist,found});