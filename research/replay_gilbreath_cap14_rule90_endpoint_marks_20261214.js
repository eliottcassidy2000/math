// Exact replay of the finite cap-14 mode-2 Rule 90 reconstruction and endpoint marks.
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

const expect={56:[422,414,10,3,null],57:[200,198,2,2,null],
 58:[72,72,0,1,[12,44,0]],59:[18,18,0,1,[7,45,1]],60:[2,2,0,1,[1,57,0]]};
const count = rows => new Set(rows.map(row => row.join(''))).size;
const check=(value,exp)=>{if(JSON.stringify(value)!==JSON.stringify(exp))throw Error(JSON.stringify({value,exp}));};
for(const [n,S] of Object.entries(shapes())){
 const G=S.map(s=>s.slice(1).map((d,i)=>d-s[i]));
 const T=G.map(g=>g.map(d=>(d/2)%2));
 const C=new Map;
 for(let i=0;i<T.length;i++){const k=T[i].join('');if(!C.has(k))C.set(k,[]);C.get(k).push(i);}
 const A=[...C.values()], groups=A.filter(a=>a.length>1);
 let pairs=0, endpoints=[0,0];
 for(const a of groups)for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){
  pairs++;const x=G[a[i]],y=G[a[j]];
  if(x[0]===y[0]&&x.at(-1)===y.at(-1))throw Error('endpoints do not separate pair');
  if(x[0]!==y[0])endpoints[0]++;
  if(x.at(-1)!==y.at(-1))endpoints[1]++;
  if(x[0]!==y[0]&&x.at(-1)!==y.at(-1))throw Error('expected exactly one changed endpoint');
  if(n==='57'){
   const k=x[0]!==y[0]?0:x.length-1;
   check([x[k],y[k]].sort((a,b)=>a-b),[8,12]);
   check(x.slice(1,-1),y.slice(1,-1));
  }
 }
 if(n==='56')check(count(T.map((w,i)=>[...w,(G[i][0]+G[i].at(-1))%3])),S.length);
 if(n==='57'){
  check(endpoints,[1,1]);
  check(count(T.map((w,i)=>[...w,(G[i][0]>>2&1)^(G[i].at(-1)>>2&1)])),S.length);
 }
 let w=T,best=null;
 for(let depth=0;w[0].length;depth++,w=w.map(r=>r.slice(1).map((x,i)=>x^r[i]))){
  if(count(w)!==S.length)break; // later rows factor through this one
  for(let len=1;len<=Math.min(w[0].length,best?.[0]??Infinity);len++)
   for(let i=0;i+len<=w[0].length;i++)
    if(count(w.map(r=>r.slice(i,i+len)))===S.length &&
      (!best||len<best[0]||(len===best[0]&&depth>best[1])))best=[len,depth,i];
 }
 check([S.length,C.size,pairs,Math.max(...A.map(a=>a.length)),best],expect[n]);
 console.log(n,expect[n],endpoints);
}
