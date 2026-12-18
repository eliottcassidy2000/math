// Replay with Node or any ES2020 JavaScript engine.
function need(b){if(!b) throw new Error("failed");}
let fixed=0, reps=0, pairs=0;
for(let n=1;n<=9;n++){
 const N=2**n;
 for(let r=0;r<=n;r++){
  const m=r===n?N:2**r, K=Math.max(Math.min(3,n),n-r);
  const S=[...new Set(Array.from({length:N/2},(_,i)=>((2*i+1)**2)%N))].filter(s=>(s-1)*m%N===0);
  const got=new Set();
  for(let t=0;t<N;t++){
   const orb=new Set(S.map(s=>s*t%N)); got.add(Math.min(...orb));
   const low=t?(t&-t):N, M=Math.min(N,low*2**K);
   need(orb.size===N/M&&[...orb].every(x=>(x-t)%M===0));
   fixed++;
  }
  need(got.size===2**K+(n-K)*2**(K-1));
 }
}
for(let n=1;n<=4;n++){
 const N=2**n, sq=[...new Set(Array.from({length:N/2},(_,i)=>(2*i+1)**2%N))], G=[];
 for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(let c=0;c<N;c++)for(let d=0;d<N;d++)if((a*d-b*c-1)%N===0)G.push([a,b,c,d]);
 for(let i=0;i<N/2;i++)for(let j=0;j<N/2;j++){
  const chi=2*i+1, psi=2*j+1;
  for(let h=0;h<96;h++){
   const u=h%N,v=(h*17+Math.floor(h/N)*3)%N, up=(h*11+Math.floor(h/N)*5)%N,vp=(h*13+Math.floor(h/N)*7+1)%N;
   const eq=(x,y,k,a,b,c,d)=> (y*c)%N===0&&(x*c)%N===0&&((k-1)*c)%N===0&&(a*x-d*y-(k-1)*b)%N===0;
   const full=G.some(([a,b,c,d])=>eq(u,up,chi,a,b,c,d)&&eq(v,vp,psi,a,b,c,d));
   let projected=false;
   for(const s of sq)for(let w=0;w<N;w++)if((s*u-up-(chi-1)*w)%N===0&&(s*v-vp-(psi-1)*w)%N===0)projected=true;
   need(full===projected); reps++;
  }
 }
}
for(let K=1;K<=48;K++){
 const a=1n<<BigInt(Math.floor((K+2)/2)),b=1n<<BigInt(Math.ceil((K+2)/2)),f=K>=3?5n:1n;
 const A=f*(a+1n),B=a+b+1n,C=f,D=b+1n;
 need(A*D-B*C===f*(1n<<BigInt(K+2)));
 if(K>=3)need(A%8n===5n*(B%8n)%8n&&C%8n===5n*(D%8n)%8n);
 pairs++;
}
console.log({fixed,reps,pairs});