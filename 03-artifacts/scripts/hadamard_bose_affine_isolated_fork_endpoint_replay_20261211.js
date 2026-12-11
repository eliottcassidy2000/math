function audit(p){
 const mod=(x,m=p)=>(x%m+m)%m,N=p*p-1;
 const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 let nu=2;while(sq.has(nu))nu++;
 const mul=([a,b],[c,d])=>[mod(a*c+nu*b*d),mod(a*d+b*c)];
 const pow=(x,e)=>{let z=[1,0];for(e=mod(e,N);e;e=Math.floor(e/2),x=mul(x,x))if(e%2)z=mul(z,x);return z};
 let h;
 outer:for(let b=1;b<p;b++) { candidate:for(let a=0;a<p;a++){
  let z=[1,0],log=new Int32Array(p*p).fill(-1);
  for(let j=0;j<N;j++){let key=z[0]+p*z[1];if(log[key]>=0)continue candidate;log[key]=j;z=mul(z,[a,b]);}
  h=[a,b,log];break outer;
 }}
 const [ha,hb,log]=h,rows=[];
 for(const [u,v] of [[1,0]])for(const r of [0]){
  const lam=mul(pow([ha,hb],r),pow([u,v],N-1));
  const A=Array.from({length:p},(_,i)=>{const [x,y]=mul(lam,[i,1]);return log[x+p*y]});
  const idx=new Map(A.map((x,i)=>[x,i]));if(idx.has(r))throw Error("present");
  const input=new Int32Array(p).fill(-1), outputs=[], direct=new Set();
  for(let b=0;b<p;b++)for(let c=b;c<p;c++){
    const a=idx.get(mod(A[b]+A[c]-r,N));if(a===undefined)continue;
    const ord=A[b]+A[c]===r+A[a];
    if(!ord)continue;
    if(input[b]>=0||input[c]>=0||a===b||a===c)throw Error("incidence");
    input[b]=input[c]=outputs.length;
    outputs.push(a);direct.add([a,b,c].sort((i,j)=>i-j).join(","));
  }
  if(direct.size!==outputs.length)throw Error("duplicate");
  const E=outputs.filter(a=>input[a]>=0).length;
  const s=r/N,H=p/2*(.5+s-s*s);
  const I=Array.from({length:5000},(_,i)=>s+(i+.5)/5000)
    .reduce((sum,t)=>sum+(1-Math.abs(t-1))*(1-Math.abs(t-2*s)),0)/5000;
  const next=outputs.map(a=>input[a]);let ps=[],nn=outputs.length,ev=0,vm=0;
    for(let j=0;j<8;j++){let c=0;for(let x=0;x<nn;x++){let t=x;for(let i=0;i<j&&t>=0;i++)t=next[t];if(t>=0)c++;}ps.push(c);}
    for(let x=0;x<nn;x++){let t=x,d=0;while(t>=0&&d<=nn){t=next[t];d++;}if(t<0&&(d-1)%2===0)ev++;}
    for(let j=0;j+1<ps.length;j+=2)vm+=ps[j]-ps[j+1];if(vm>ev)throw Error("depth");
    let nu=null, fork=null;
    if(r===0){
     const kids=Array.from({length:nn},()=>[]);let visited=0;
     next.forEach((x,i)=>{if(x>=0)kids[x].push(i);});
     fork=[0,0,0,0];
     for(let x=0;x<nn;x++)if(kids[x].length===2){
      fork[0]++;
      fork[1]+= +(next[x]>=0);
      fork[2]+=kids[x].reduce((s,y)=>s+kids[y].length,0);
      if(next[x]<0&&kids[x].every(y=>!kids[y].length))fork[3]++;
     }
     if(fork[3]<fork[0]-fork[1]-fork[2])throw Error("fork union");
     function tree(x){visited++;let base=0,bonus=0;
      for(const y of kids[x]){const [f,b]=tree(y);base+=f;bonus=Math.max(bonus,1+b-f);}
      return [base+bonus,base];
     }
     nu=0;for(let x=0;x<nn;x++)if(next[x]<0)nu+=tree(x)[0];
     if(visited!==nn||nn-nu<ev+fork[3])throw Error("matching");
    }
    rows.push({p,u,v,r,ps,ev,vm,fork,minimum:nu===null?null:nn-nu});
 }
 return rows;
}

for(const q of [101,401,1009,2003])console.log(audit(q)[0]);
