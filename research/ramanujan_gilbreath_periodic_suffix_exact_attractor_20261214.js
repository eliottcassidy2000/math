// Exhaustive small-cap check. Run with Node.
const result=(()=>{
let examined=0,max={};
for(let C=1;C<=8;C++)for(let r=1;r<=4;r++){
  const N=(C+1)**r;
  for(let id=0;id<N;id++){
    let code=id, word=Array.from({length:r},()=>{let v=code%(C+1);code=Math.floor(code/(C+1));return v;});
    const f=x=>word.reduce((v,e)=>Math.abs(v-e),x);
    const bisect=(pred)=>{let a=0,b=2*C;while(a<b){const m=(a+b)>>1;if(pred(m)) b=m;else a=m+1;}return a;};
    const lo=bisect(t=>f(t/2)<=t/2), hi=2*C-bisect(t=>f(C-t/2)>=C-t/2);
    let a=lo/2,b=hi/2;
    if(a===b){let c=a,rad=Math.min(c,C-c);for(const e of word){rad=Math.min(rad,Math.abs(c-e));c=Math.abs(c-e);}if(c!==a)throw Error('center');a-=rad;b+=rad;}
    let J=Array.from({length:C+1},(_,i)=>i), t=0;
    for(;;){let K=[...new Set(J.map(f))].sort((x,y)=>x-y); if(J.join()===K.join()) break;J=K;t++;}
    if(J[0]!==a||J.at(-1)!==b||t>C-1)throw Error('attractor '+word);
    for(let pi=0;pi<2;pi++){
      let Jp=Array.from({length:C+1},(_,i)=>i).filter(i=>i%2===pi);
      for(let j=0;j<t;j++) Jp=[...new Set(Jp.map(f))].sort((x,y)=>x-y);
      const out=(pi+t*word.reduce((u,e)=>u+e,0))%2;
      if(Jp.join()!==J.filter(i=>i%2===out).join())throw Error('parity');
    }
    if(t===C-1) max[C]=word;
    examined++;
  }
}
return {examined,max};
})();
if(result.examined!==17684)throw Error("incomplete replay");
console.log(result);
