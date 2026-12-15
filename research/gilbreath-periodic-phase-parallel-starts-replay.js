function exact(q){
 const Q=q*q,a0=new Uint16Array(Q),a1=new Uint16Array(Q),res=new Uint16Array(Q);
 for(let i=0;i<Q;i++){
  const r=(i/q)|0,v=i%q,b=(r+v)%q;
  res[i]=b;a0[i]=b*q+(v+q-1)%q;a1[i]=b*q+(v+1)%q;
 }
 const inv=Array(q).fill(0);inv[1]=1;
 for(let i=2;i<q;i++)inv[i]=(q-Math.floor(q/i)*inv[q%i]%q)%q;
 const low=(n)=>n>=32?-1:n<=0?0:(2**n-1)|0;
 const fullL=low(q),fullH=low(q-32);
 const mL=new Int32Array(Q),mH=new Int32Array(Q);
 const mod=(x)=>((x%q)+q)%q;
 function feasible(t,trace=false){
  for(let c=1;c<=q>>1;c++){
   mL.fill(fullL);mH.fill(fullH);
   for(let j=1;j<q;j++)for(let r=0;r<q;r++){
    const z=j+q*mod(-r*inv[c*j%q]);
    for(let time of [z,z+Q]){
     const lo=Math.max(0,time-t+1),hi=Math.min(q-1,time);
     if(lo<=hi){
      mL[j*q+r]&=~(low(hi+1)^low(lo));
      mH[j*q+r]&=~(low(hi-31)^low(lo-32));
     }
    }
   }
   for(let x=1;x<q;x++)for(let v=0;v<q;v++){
    const from=x*q+v,to=x*q+(v+c)%q;
    let l=LL,h=HH,L=L2,H=H2,a=A,b=B,len=1;
    l[from]=fullL;h[from]=fullH;a[0]=from;
    for(let j=1;j<q&&len;j++){
     let out=0,base=j*q;
     for(let i=0;i<len;i++){
      let id=a[i],iL=l[id]&mL[base+res[id]],iH=h[id]&mH[base+res[id]];
      l[id]=h[id]=0;if(!(iL|iH))continue;
      let u=a0[id],w=a1[id];
      if(!(L[u]|H[u]))b[out++]=u;
      if(!(L[w]|H[w]))b[out++]=w;
      L[u]|=iL;H[u]|=iH;L[w]|=iL;H[w]|=iH;
     }
     let tmp=l;l=L;L=tmp;tmp=h;h=H;H=tmp;tmp=a;a=b;b=tmp;len=out;
    }
    let starts1=0,starts2=0;
    for(let i=0;i<len;i++){let id=a[i];if(a0[id]===to||a1[id]===to){starts1|=l[id];starts2|=h[id];}l[id]=h[id]=0;}
    if(starts1||starts2){
     if(!trace)return true;
     const s=starts1?31-Math.clz32(starts1&-starts1):63-Math.clz32(starts2&-starts2);
     const P=new Int32Array(q*Q).fill(-1),cur=new Set([from]);
     let active=cur;
     for(let j=1;j<=q;j++){
      const next=new Set();
      for(let id of active)for(let w of [a0[id],a1[id]]){
       if(j<q && !(s<32?(mL[j*q+res[id]]>>>s&1):(mH[j*q+res[id]]>>>(s-32)&1)))continue;
       if(j===q&&w!==to)continue;
       next.add(w);P[(j-1)*Q+w]=id;
      }
      active=next;
     }
     if(!active.has(to))throw Error('missing trace');
     let id=to,word='';
     for(let j=q-1;j>=0;j--){const p=P[j*Q+id];word=(a1[p]===id?'+':'-')+word;id=p;}
     let r=x,u=v;
     for(let j=0;j<s+t;j++){if(j>=s&&r===0)throw Error('zero');r=(r+u)%q;u=mod(u+(word[j%q]==='+'?1:-1));}
     return {q,t,signs:t-2,s,c,x,v,word};
    }
   }
  }
  return false;
 }
 const LL=new Int32Array(Q),HH=new Int32Array(Q),L2=new Int32Array(Q),H2=new Int32Array(Q),A=new Uint16Array(Q),B=new Uint16Array(Q);
 let lo=q,hi=Q;
 while(hi-lo>1){const mid=(lo+hi)>>1;if(feasible(mid))lo=mid;else hi=mid;}
 return feasible(lo,true);
}
const results=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61].map(exact);
if(results.map(x=>x.signs).join()!=="5,16,33,80,110,185,222,326,518,583,824,1008,1098,1256,1650,1881,2003")throw Error("ceiling mismatch");
console.log(results);