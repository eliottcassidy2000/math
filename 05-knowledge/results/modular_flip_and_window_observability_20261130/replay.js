function hs(n){
  const E=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)E.push([u,v]);
  const N=2**E.length,h=[];
  for(let x=0;x<N;x++){
    let A=Array(n).fill(0);
    E.forEach(([u,v],i)=>{if((x>>i)&1)[u,v]=[v,u];A[u]|=1<<v;});
    const F=Array.from({length:1<<n},()=>Array(n).fill(0));
    for(let v=0;v<n;v++)F[1<<v][v]=1;
    for(let s=1;s<1<<n;s++)for(let u=0;u<n;u++)if(F[s][u])
      for(let v=0;v<n;v++)if((A[u]>>v&1)&&!(s>>v&1))F[s|1<<v][v]+=F[s][u];
    h.push(F.at(-1).reduce((a,b)=>a+b));
  }
  return [E,h];
}
function assert(a){if(!a)throw Error("certificate failed");}
function check(){
  for(let n=3;n<=5;n++){
    const [E,h]=hs(n), U=h.length-1;
    for(const m of [2,3,4,5,6,8,9,12]){
      const S=[];
      for(let d=0;d<=U;d++)if(h.every((z,x)=>(z-h[x^d])%m===0))S.push(d);
      if(m===2)assert(S.length===U+1);
      else if(n===4&&m===4){
        const C=new Set();
        for(let p=0;p<1<<n;p++){
          const d=E.reduce((a,[u,v],i)=>a+((((p>>u)^(p>>v))&1)<<i),0);
          C.add(d);C.add(d^U);
        }
        assert(S.length===16&&S.every(x=>C.has(x)));
      }else assert(S.length===2&&S[0]===0&&S[1]===U);
    }
    const A=[0];
    for(let i=0;i<E.length;i++){A.push(1<<i);for(let j=0;j<i;j++)A.push((1<<i)^(1<<j));}
    if(n===5){
      assert(A.every(a=>(h[22^a]-h[51^a])%4===0));
      assert(h[22^26]===11&&h[51^26]===13);
    }
    const signatures={};
    for(let m of [3,4,6,8]){
      const Z=new Set();
      for(let x=0;x<h.length/2;x++)Z.add(A.map(y=>h[x^y]%m).join(","));
      signatures[m]=Z.size;
    }
    console.log("n",n,"all-mask stabilizers tested; radius-two quotient sizes",JSON.stringify(signatures));
  }
  for(let n=6;n<=16;n+=2){
    const C=n-3;
    assert(((1n<<BigInt(C-1))-1n)%2n===1n);
  }
  for(const [L,R] of [[2,2],[3,2],[4,2],[2,3],[3,3],[4,3]]){
    const N=L*R,M=2**N,seen=new Map();
    for(let x=0;x<M;x++){
      const b=Array.from({length:N},(_,i)=>x>>i&1);
      const k=Array.from({length:N-L+1},(_,i)=>b.slice(i,i+L).reduce((s,v)=>s+v,0)).join();
      seen.set(k,(seen.get(k)||0)+1);
    }
    const amb=[...seen.values()].filter(a=>a>1).reduce((s,a)=>s+a,0);
    assert(amb===M-2*(2**R-1)**L+(2**R-2)**L);
    console.log("window",L,R,"ambiguous",amb,"of",M);
  }
  for(let m=2;m<=5;m++){
    const n=2*m+1,[a,b]=[0,1].map(p=>{
      const F=Array.from({length:1<<n},()=>Array(n).fill(0));
      for(let v=0;v<n;v++)F[1<<v][v]=1;
      for(let S=1;S<1<<n;S++)for(let u=0;u<n;u++)if(F[S][u])
        for(let v=0;v<n;v++)if(!(S>>v&1)){
          let e=Math.abs(u-v)===2&&Math.min(u,v)%2===p;
          if((u<v)!==e)F[S|1<<v][v]+=F[S][u];
        }
      return F.at(-1).reduce((x,y)=>x+y);
    });
    assert(a===3**m&&b===3**(m-1));
  }
}
check();
