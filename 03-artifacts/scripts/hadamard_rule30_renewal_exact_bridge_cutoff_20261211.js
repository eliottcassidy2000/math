'use strict';
// Check exact rational factor cancellation on many horizons and noncontiguous reads.
function next(h, P) {
  const out = Array(h.length+P).fill(0n);
  for(let s=0;s<h.length;s++) for(let g=1;g<=P;g++) out[s+g]+=h[s];
  return out;
}
let grids=0, fibres=0;
for(let P=2;P<=5;P++) for(let n=2;n<=6;n++){
  let hs=[[1n]]; for(let j=0;j<n;j++) hs.push(next(hs[j],P));
  const tapes=[];
  function list(a){if(a.length===n)tapes.push(a);else for(let g=1;g<=P;g++) list([...a,g]);}
  list([]);
  for(let H=n;H<=n*P;H++){
    const bank=new Map(); let legal=0n;
    for(const a of tapes){
      const d=H-a.reduce((s,x)=>s+x,0);
      if(d<0)continue;
      // First and last lag, as in the note, but choose a different second read
      // upon an even first read, illustrating adaptive observation.
      const j=a[0]%2===0?1:n-1;
      const key=[a[0],a[j],d].join(',');
      bank.set(key,(bank.get(key)??0n)+1n);legal++;
    }
    const zNumer=2n,zDenom=3n,Znum=Array.from({length:P},(_,i)=>zNumer**BigInt(i+1)*zDenom**BigInt(P-i-1)).reduce((x,y)=>x+y,0n);
    const QcommonNum=(zDenom-zNumer)*zNumer**BigInt(H)*zDenom**BigInt(P*n-H);
    const QcommonDen=zDenom*Znum**BigInt(n);
    if(QcommonNum<=0n||QcommonDen<=0n)throw Error('rational sign');
    let sums=0n, obs=0;
    for(let a=1;a<=P;a++) for(let b=1;b<=P;b++) for(let d=0;d<=H;d++){
      const ways=hs[n-2][H-a-b-d]??0n;
      const exact=bank.get([a,b,d].join(','))??0n;
      if(exact!==ways)throw Error(JSON.stringify([P,n,H,a,b,d]));
      // Both tilted conditional numerators have common denominator QcommonDen.
      // Written independently, the tilt exponents add back to H.
      if(ways){
        const exp=H-a-b-d;
        const tiltedNum=ways*(zDenom-zNumer)*zNumer**BigInt(a+b+d)*zNumer**BigInt(exp)*zDenom**BigInt(P*n-H);
        if(tiltedNum!==exact*QcommonNum)throw Error('rational weighting');
        obs++;
      }
      sums+=ways;
    }
    if(sums!==legal||legal!==hs[n].slice(0,H+1).reduce((s,x)=>s+x,0n))throw Error('normalizer');
    if(P===4&&n===4&&H===9&&(legal!==106n||obs!==48))throw Error('note fixture');
    grids++;fibres+=obs;
  }
}
console.log({grids,fibres});
