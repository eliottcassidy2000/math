// node gilbreath-dyadic-driver-distance-replay.js
const pop = n => n.toString(2).replaceAll("0","").length;
let total=0;
for (const L of [2,4,8,16]) {
  const gap=Array(L).fill(Infinity), end=gap.slice(), joint=gap.slice();
  for (let z=1;z<2**L;z++) {
    const a=Array.from({length:L},(_,i)=>z>>i&1), b=a.slice();
    for(let s=1;s<L;s*=2) for(let i=0;i<L;i++) if(!(i&s)) b[i]^=b[i+s];
    const m=b.indexOf(1), w=a.reduce((s,v)=>s+v,0);
    gap[m]=Math.min(gap[m],w);
    if(m) {
      let c=0,e=0;
      for(const v of a){ c^=v; e+=c; }
      e=Math.min(e,L+1-e);
      end[m]=Math.min(end[m],e);
      joint[m]=Math.min(joint[m],w+e);
    }
    total++;
  }
  for(let m=0;m<L;m++) {
    const g=2**pop(m), e=m?2**pop(m-1):0;
    if(gap[m]!==g || (m && (end[m]!==e || joint[m]!==g+e))) throw Error([L,m]);
  }
}
console.log(total+" exact parity words checked");
