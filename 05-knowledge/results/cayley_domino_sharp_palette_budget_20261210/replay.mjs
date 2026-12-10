// node replay.mjs: exact three-state minima, quotienting only common translation and color permutations
const report=[];
for(const p of [2,3,5,7]){
  const all=(1<<p)-1;
  const rot=(a,k)=>((a<<k)|(a>>(p-k)))&all;
  const canon=s=>{
    let z=Infinity;
    for(let k=0;k<p;k++){
      const t=s.map(x=>rot(x,k)).sort((a,b)=>a-b);
      z=Math.min(z,t[0]+(t[1]<<p)+(t[2]<<(2*p)));
    }
    return z;
  };
  let set=new Set();
  for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(a||b)set.add(canon([1,1<<a,1<<b]));
  const out=[];
  for(let m=1;m<=2*p-3;m++){
    const next=new Set();let min=p;
    for(const z of set){
      const s=[z&all,(z>>p)&all,(z>>(2*p))&all];
      min=Math.min(min,(s[0]|s[1]|s[2]).toString(2).replaceAll("0","").length);
      for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(a||b)
        next.add(canon([s[1]|s[2],rot(s[0]|s[2],a),rot(s[0]|s[1],b)]));
    }
    if(min!==Math.min(p,1+Math.ceil(m/2)))throw Error("unexpected minimum");
    out.push(min);set=next;
  }
  report.push([p,out]);
}
console.log(report);
