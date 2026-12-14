// Cap-14 mode-2 exact tap and conflict graph replay. Run with Node.js.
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




const S=shapes(), must=x=>{if(!x)throw Error("certificate");};
const diagnostic=a=>{let g=[];for(let i=0;i<a.length;i+=3)g.push(a[i]+2*a[i+1]+4*a[i+2]);let d=g.slice(0,-1),e=[];while(d.length){e.push(d.at(-1));d=d.slice(1).map((x,i)=>Math.abs(x-d[i]));}while(e.length&&e.at(-1)<2)e.pop();let R=e.reduce((r,x)=>Math.max(x,r-x),0),f=x=>e.reduce((r,b)=>Math.abs(r-b),x),p=f(g.at(-1)),m=0;for(let a=1;a<g.at(-1);a++)if(R&&p<R&&f(a)>=R)m|=1<<a;return [+(R>0&&p>=R),m].join();};
function check(E,T){
  const n=1<<(T.length-1),p=Int16Array.from({length:n},(_,i)=>i),w=new Uint8Array(n);
  function root(x){let z=0;while(p[x]!==x){z^=w[x];x=p[x];}return (x<<1)|z;}
  for(const [x,y] of E){let X=0,Y=0;for(const j of T){X=(X<<1)|x[j];Y=(Y<<1)|y[j];}
   let A=[],B=[];for(let j=0;j<T.length;j++){let m=(1<<j)-1; A.push(((X>>(j+1))<<j)|(X&m));B.push(((Y>>(j+1))<<j)|(Y&m));}
   let f=A[0],g=B[0];for(let j=0;j<T.length;j++){
     let a=root(A[j]),b=root(g);if((a>>1)===(b>>1)){if(a===b)return false;}else{p[a>>1]=b>>1;w[a>>1]=(a^b^1)&1;}
     a=root(f);b=root(B[j]);if((a>>1)===(b>>1)){if(a===b)return false;}else{p[a>>1]=b>>1;w[a>>1]=(a^b^1)&1;}
   }
  }
  return true;
}
function data(n,k,d,j,wantDiagnostic){
 const G=S[n].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2)),X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
 const F=new Map(); G.forEach((g,i)=>{let r=g.map(x=>x&1);for(let t=0;t<d;t++)r=r.slice(1).map((v,p)=>v^r[p]);
 const k0=r.slice(j,j+k).join('');if(!F.has(k0))F.set(k0,[]);F.get(k0).push(i);});
 must([...F.values()].every(a=>a.length<=2));
 return {N:X[0].length,E:[...F.values()].filter(a=>a.length===2).map(([u,v])=>[X[u],X[v]]).filter(([a,b])=>!wantDiagnostic||diagnostic(a)!==diagnostic(b))};
}
function exhaustive(E,N,F,stop){
 const A=Array.from({length:N},(_,i)=>i).filter(x=>!F.includes(x));
 const D=E.map(([x,y])=>x.map((a,i)=>a^y[i]));
 must(F.every(i=>D.some(d=>d[i]&&d.reduce((s,x)=>s+x,0)===2&&F.reduce((s,j)=>s+d[j],0)===2)));
 const rows=D.map(d=>({d,b:F.reduce((s,i)=>s+d[i],0),weight:d.reduce((s,x)=>s+x,0)})).filter(r=>r.b<2).sort((a,b)=>a.weight-b.weight);
 for(let size=F.length;size<=stop;size++){
  let tested=0,hits=0,t=[];
  function go(i){
   if(t.length===size-F.length){
    tested++;
    for(const{d,b}of rows){let s=b;for(const x of t)s+=d[x];if(s<2)return;}
    hits+=Number(check(E,[...F,...t].sort((a,b)=>a-b)));return;
   }
   for(let j=i;j<=A.length-(size-F.length-t.length);j++){t.push(A[j]);go(j+1);t.pop();}
  }
  go(0);console.log({size,tested,hits});must(!hits||size===8&&stop===8);
 }
}
{
 const {E,N}=data(58,7,44,3,false);must(E.length===20);
 exhaustive(E,N,[3,4,165,166],7);
 const T=[3,4,7,75,90,134,165,166];must(check(E,T));
 const c=new Set([16,39,51,55,64,72,80,99,103,106,113,114,115,116,117,118,119,120,121,122,123]),reads=x=>T.map((_,j)=>T.filter((_,i)=>i!==j).reduce((s,p)=>2*s+x[p],0));
 must(E.every(([x,y])=>reads(x).every(a=>reads(y).every(b=>c.has(a)!==c.has(b)))));
 const cubic=[16,18,24,26,35,42,44,64,65,66,67,80,82,97,98,104], val=(a,ms)=>ms.reduce((z,i)=>z^Number((a&i)===i),0);
 must(E.every(([x,y])=>reads(x).every(a=>reads(y).every(b=>val(a,cubic)!==val(b,cubic)))));
 const quadratic=Array.from({length:128},(_,i)=>i).filter(i=>i.toString(2).replace(/0/g,'').length<=2), basis=new Map();
 let inconsistent=false;
 for(const[x,y]of E)for(const a of reads(x))for(const b of reads(y)){
   let z=1n;quadratic.forEach((i,j)=>{if(((a&i)===i)!==((b&i)===i))z|=2n<<BigInt(j);});
   while(z>1n){let i=z.toString(2).length-1;if(basis.has(i))z^=basis.get(i);else{basis.set(i,z);z=0n;break;}}
   if(z===1n)inconsistent=true;
 }
 must(inconsistent);
}
{
 const {E,N}=data(57,10,44,1,true);must(E.length===12);
 exhaustive(E,N,[0,1,165,166],process.argv.includes('--full')?8:7);
 must(check(E,[0,1,4,23,49,164,165,166]));
}
{
 const {E,N}=data(58,7,44,3,true);must(E.length===6);
 must(Array.from({length:N},(_,j)=>j).filter(i=>E.every(([a,b])=>a[i]!==b[i])).join()==='84');
 must(check(E,[43,84,127]));
}
