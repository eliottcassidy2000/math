function verify(p,seed){
 const mod=a=>(a%p+p)%p, norm=(a,e)=>{let h=0;for(let i=0;i<e;i++)h+=a[i]*a[i];return h};
 let D=2;const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));while(sq.has(D))D++;
 const m=(a,b)=>[mod(a[0]*b[0]+D*a[1]*b[1]),mod(a[0]*b[1]+a[1]*b[0])];
 const f=(a,b)=>a.map((x,i)=>mod(x-b[i]));
 let I=new Set();for(let x=0;x<p;x++)for(let y=0;y<p;y++)I.add(m([x,y],[x,y]).join());
 let eta;for(let x=0;x<p&&!eta;x++)for(let y=0;y<p;y++)if(!I.has([x,y].join())){eta=[x,y];break;}
 const N=a=>f(m(a.slice(0,2),a.slice(0,2)),m(eta,m(a.slice(2,4),a.slice(2,4))));
 const dot=(a,b)=>mod(a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3]);
 const inv=x=>{for(let y=1;y<p;y++)if(x*y%p===1)return y;throw "zero"};
 const proj=(q)=>q[0]?q[1]*inv(q[0])%p:p;
 const generate=()=>Array.from({length:4},()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%p));
 const scale=(a,b,s)=>a.map((x,i)=>mod(x+s*b[i]));
 const T=(a,b)=>a.some(Boolean)&&b.some(Boolean)&&Array.from({length:p},(_,s)=>s).every(s=>scale(b,a,s).some(Boolean));
 let lines=0,tan2=0,tan0=0;
 for(let j=0;j<512;j++){let a=generate(),b=generate();if(!T(a,b)){j--;continue;}
  const c2=N(b),c0=N(a),c1=f(f(N(scale(a,b,1)),c0),c2);
  const c01=mod(c0[0]*c1[1]-c0[1]*c1[0]),c02=mod(c0[0]*c2[1]-c0[1]*c2[0]),c12=mod(c1[0]*c2[1]-c1[1]*c2[0]);
  const discr=mod(c02*c02-c01*c12);
  const h=Array(p+1).fill(0);for(let t=0;t<p;t++)h[proj(N(scale(a,b,t)))]++;h[proj(c2)]++;
  let ones=h.filter(x=>x===1).length;
  if(h.some(x=>x>2)||!discr||ones!==(sq.has(discr)?2:0))throw [p,a,b,h,discr];
  tan2+=ones===2;tan0+=ones===0;lines++;
 }
 return {p,lines,tan0,tan2};
}
for(let p of [3,5,7,11,13])console.log(verify(p,20261210+p));
