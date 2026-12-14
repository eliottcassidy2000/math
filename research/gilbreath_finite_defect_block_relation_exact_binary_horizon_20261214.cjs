// Binary linear-relation replay: finite-defect clean counts and apex rail.
const bit=i=>1n<<BigInt(i), mask=n=>bit(n)-1n;
function elim(rows,n){
 const b=Array(n).fill(0n);
 for(let v of rows)for(let i=0;i<n&&v;i++)if(v&bit(i)){if(b[i])v^=b[i];else{b[i]=v;break;}}
 return b;
}
function seed(e,j,Q){
 let out=[],a=e;
 for(let t=0;t<Q;t++){
  for(let i=0;i<j;i++)if((a>>BigInt(i)&3n)===3n){
   let m=0n;for(let s=t+1;;s=(s-1)&(t+1)){m^=bit(i+s);if(!s)break;}
   out.push([m,i+t+1]);
  }
  a^=a>>1n;
 }
 return out;
}
function direct(e,j,N){
 const a=seed(e,j,2**Math.ceil(Math.log2(N+2))).filter(([,d])=>d<=N).map(([m])=>m);
 let v=0n;for(let s=N;;s=(s-1)&N){v^=bit(s);if(!s)break;}
 const total=N+1-elim(a,N+1).filter(Boolean).length;
 return [BigInt(total),total===N+1-elim([...a,v],N+1).filter(Boolean).length];
}
function compact(e,j,N){
 let Q=1;while(Q<=j)Q*=2;
 const A=seed(e,j,Q), n=N/BigInt(Q),r=Number(N%BigInt(Q));
 const u=Q+1,m=mask(u);let l=0n;for(let s=r;;s=(s-1)&r){l^=bit(s);if(!s)break;}
 const comp=(x,y)=>{
  const a=x[0].map(v=>(v>>BigInt(u))|((v&m)<<BigInt(u)));
  const b=y[0].map(v=>(v&m)|((v>>BigInt(u))<<BigInt(2*u)));
  const b3=elim([...a,...b],3*u);
  return [b3.slice(u).filter(Boolean).map(v=>v>>BigInt(u)),x[1]+y[1]+BigInt(u-b3.slice(0,u).filter(Boolean).length)];
 };
 const id=[Array.from({length:u},(_,i)=>bit(i)|bit(i+u)),0n];
 function rel(w,last){const U=A.filter(([,d])=>!last||d<Q||d-Q<=r)
   .map(([v])=>(v&mask(Q))|((v>>BigInt(Q))<<BigInt(u)));
 return [[...U,bit(Q)|bit(Q+u)|(w?l:0n)],0n];}
 const zero=[rel(false,false)];
 function zeros(k){let a=id,i=0;while(k){if(!zero[i])zero[i]=comp(zero[i-1],zero[i-1]);if(k&1n)a=comp(a,zero[i]);i++;k>>=1n;}return a;}
 const one=rel(true,false), W=new Map([[0n,one]]);
 function lead(x){return 1n<<BigInt(x.toString(2).length-1);}
 function full(x){if(W.has(x))return W.get(x);let B=lead(x),h=x-B,a=full(h);let out=comp(comp(a,zeros(B-h-1n)),a);W.set(x,out);return out;}
 function pref(x,k){
  if(k===0n)return id;if(k===x+1n)return full(x);
  let B=lead(x),h=x-B;
  if(k<=h+1n)return pref(h,k);
  if(k<=B)return comp(full(h),zeros(k-h-1n));
  return comp(comp(full(h),zeros(B-h-1n)),pref(h,k-B));
 }
 const tail=A.filter(([,d])=>d<=r).map(([v])=>v);
 const pad=Array.from({length:Q-1-r},(_,i)=>bit(r+1+i));
 if(n===0n){const base=[...tail,...pad];const s=Q-elim(base,Q).filter(Boolean).length;return [BigInt(s),s===Q-elim([...base,l],Q).filter(Boolean).length];}
 const S=comp(pref(n,n-1n),rel(Boolean(n&1n),true));
 const base=[...S[0],bit(Q),...[...tail,...pad].map(v=>v<<BigInt(u))];
 const total=2*u-elim(base,2*u).filter(Boolean).length;
 const zeroApex=2*u-elim([...base,(l|bit(Q))<<BigInt(u)],2*u).filter(Boolean).length;
 return [BigInt(total)+S[1],total===zeroApex];
}
let checked=0;
for(let j=0;j<6;j++)for(let e=2**j;e<2**(j+1);e++)for(let N=j;N<=35;N++){
 const a=compact(BigInt(e),j,BigInt(N)), b=direct(BigInt(e),j,N);
 if(a.join()!==b.join())throw Error([e,j,N,a,b].join());checked++;
}
const big=compact(0b100000001n,8,10n**30n+7n);
console.log({checked,big:big.map(String)});
function checkPeriodic(){
let checked=0;
for(let Q of [1,2,4,8])for(let iter=0;iter<25;iter++){
  const m=BigInt((53*iter+6781)%(2**Q)), f=BigInt((151*iter+4217)%(2**Q));
  const bit=i=>1n<<BigInt(i);
  for(let N=0;N<=36;N+=3){
   let d=Array.from({length:N+1},(_,i)=>Number((m>>BigInt(i%Q)^f>>BigInt(i))&1n)), expect=[],actual=[];
   function row(i,t,k=0,extra=false){let w=0n;for(let s=t;;s=(s-1)&t){w^=bit(i+s+k);if(!s)break;}return extra?w^(w<<BigInt(Q)):w;}
   for(let t=0;t<=N;t++){for(let i=0;i<d.length-1;i++)if(d[i]&&d[i+1])expect.push(row(i,t+1));d=d.slice(1).map((v,i)=>v^d[i]);}
   d=Array.from({length:N+1},(_,i)=>Number((m>>BigInt(i%Q)^f>>BigInt(i))&1n));
   for(let t=0;t<Math.min(Q,N+1);t++){for(let i=0;i<d.length-1;i++)if(d[i]&&d[i+1])actual.push(row(i,t+1));d=d.slice(1).map((v,i)=>v^d[i]);}
   let g=f;
   for(let t=0;t<Q;t++){
    for(let i=0;i<Q-1;i++)if((g>>BigInt(i)&3n)===3n){
      for(let k=0;i+t+1+k+Q<=N;k+=Q)actual.push(row(i,t+1,k,true));
    }
    g^=g>>1n;
   }
   function basis(a){const b=Array(N+1).fill(0n);for(let x of a)for(let i=0;i<=N&&x;i++)if(x&bit(i)){if(b[i])x^=b[i];else{b[i]=x;break;}}return b;}
   const aa=basis(actual).filter(Boolean).length,bb=basis(expect).filter(Boolean).length,cc=basis([...actual,...expect]).filter(Boolean).length;
   if(aa!==bb||aa!==cc)throw Error(JSON.stringify({Q,iter,N}));checked++;
  }
}
return checked;
}
console.log({periodicPrefixChecks:checkPeriodic()});