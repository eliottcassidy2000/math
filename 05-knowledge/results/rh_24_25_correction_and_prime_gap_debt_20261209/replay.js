"use strict";
// Run: node replay.js /path/to/Odlyzko-zeros1
// Input: https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1
const test = (data, log = console.log) => {
  const a = data.trim().split(/\s+/).slice(0,264).map(s => {
    if (!/^\d+\.\d{9}$/.test(s)) throw Error("expected nine-place ordinates");
    return BigInt(s.replace(".",""));
  });
  const assert = (v, s) => { if (!v) throw Error(s); };
  assert(a.length === 264 && a.every((x,i)=>i===0 || x>a[i-1]),"ordered coverage");
  const bound=3n*a.slice(0,6).reduce((x,y)=>x+y,0n);
  assert(a.at(-1)>bound+100n,"coverage above all mixed frequencies");
  let min=1n<<80n;
  const abs=x=>x<0n?-x:x;
  for(let w=0;w<7**6;w++){
    let v=w,s=0n,non=0,last=0;
    for(let i=0;i<6;i++){
      let k=v%7-3;v=Math.floor(v/7);
      if(k){non++;last=Math.abs(k);s+=BigInt(k)*a[i];}
    }
    if(non===0 || (non===1 && last===1)) continue;
    let x=abs(s), lo=0,hi=a.length;
    while(lo<hi){let m=(lo+hi)>>1;if(a[m]<x)lo=m+1;else hi=m;}
    for (const y of [0n,a[lo],a[lo-1]]) if(y!==undefined && abs(y-x)<min) min=abs(y-x);
  }
  assert(min===13051n,"zero relation or mixed resonance");

  const M=10n**24n,z=10206207262n*10n**14n,C=4619142n*10n**16n;
  const cd=(a,b)=>(a+b-1n)/b;
  const isqrt=n=>{
    let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
    while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}
  };
  assert(24n*z*z>25n*M*M && 24n*(z-10n**14n)**2n<25n*M*M,"sqrt bounds");
  let sum=0n,mass=0n,lower=0n;
  for (let i=0;i<48;i++){
    const g=(a[i]+500000n)/1000000n;
    const num=g*4082199452n, den=200000000000000n;
    assert(num<3n*den,"small sine argument");
    let s=0n, fac=1n;
    for(let d=1;d<=39;d++){
      fac*=BigInt(d);
      if(d%2)s+=(d%4===1?1n:-1n)*(M*num**BigInt(d)/(fac*den**BigInt(d)));
    }
    const err=2042n*10n**16n+10n**4n;
    const u=abs(s)+err;
    const norm=isqrt((z-M)**2n+cd(4n*z*u*u,M))+1n;
    sum+=cd(2n*norm*1000000n,(g-1n)**2n);
    mass+=2n*M*1000000n/(250000n+(g+1n)**2n);
    if(i<6)lower+=4n*(abs(s)-err)*1000000n/(2250000n+(g+1n)**2n);
  }
  const upper=sum+cd((z+M)*(C-mass),M);
  assert(upper<621n*10n**20n,"48-pair upper bound");
  assert(lower>192n*10n**20n,"six-pair lower bound");
  log({gap_nanos:String(min), spectral_upper:Number(upper)/Number(M),
       six_amplitudes_lower:Number(lower)/Number(M)});
};
if (typeof module !== "undefined") {
  module.exports=test;
  if (require.main===module) test(require("node:fs").readFileSync(process.argv[2],"utf8"));
}
