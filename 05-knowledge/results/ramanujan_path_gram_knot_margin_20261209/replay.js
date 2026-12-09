"use strict";
// node replay.js /path/to/Odlyzko-zeros1
// Source: https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1
function main(data) {
  const K=[4,3,3,3,3,3,3,3], guard=(x,s)=>{if(!x) throw Error(s)};
  const g=data.trim().split(/\s+/).slice(0,453).map(x=>{
    guard(/^\d+\.\d{9}$/.test(x),"expected nine-digit ordinates");
    return Number(x.replace(".",""));
  });
  const sup=K.reduce((a,k,i)=>a+k*g[i],0), sumK=K.reduce((a,k)=>a+k,0);
  const err=3*(sumK+1);
  guard(g.length===453 && g.every((x,i)=>Number.isSafeInteger(x)&&(!i||x>g[i-1])),"table");
  guard(Number.isSafeInteger(sup)&&g.at(-1)>sup+err,"complete coverage");
  let least=Infinity, count=0;
  function walk(i,s,len){
    if(i===K.length) {
      if(len<=1) return;
      count++;
      const x=Math.abs(s);
      let lo=0,hi=g.length;
      while(lo<hi){const m=(lo+hi)>>1;if(g[m]<x)lo=m+1;else hi=m;}
      least=Math.min(least,x,g[lo]-x,lo?x-g[lo-1]:Infinity);
      return;
    }
    for(let k=-K[i];k<=K[i];k++) walk(i+1,s+k*g[i],len+Math.abs(k));
  }
  walk(0,0,0);
  guard(count===7411870 && least===998 && least>err,"separation certificate");
  const a=[5687n,3783n,3143n,2532n,2314n,1981n,1786n,1662n];
  const D=200000000000000n,Q=5040n*D**7n;
  let weighted=0n;
  for(let i=0;i<a.length;i++){
    const u=BigInt(Math.round(g[i]/1e6)), p=u*4082199452n;
    guard(p<D&&Math.abs(g[i]-Number(u)*1e6)+3<1e6,"rounding and angle");
    const num=5040n*p*D**6n-840n*p**3n*D**4n+42n*p**5n*D**2n-p**7n;
    const v=(u+1n)**2n+2250000n;
    guard(101n*(10n**9n*num-20422n*Q)*10n**12n > a[i]*25n*10n**9n*Q*v,"amplitude floor");
    weighted += a[i]*(i===0?866n:809n);
  }
  guard(weighted===18840551n && weighted-13750000n>5090000n,"margin");
  return {checked:count,separationBillionths:least,allowanceBillionths:err,weightedAmplitudeBillionths:Number(weighted)};
}

console.log(main(require("fs").readFileSync(process.argv[2],"utf8")));
