// Degree-p first-carry criterion from
// https://github.com/eliottcassidy2000/absolute-shtuka/blob/66e5699b2e712e219ed5b5f0eb6b2b172736ec69/sources/project11-roth-first-witt-carry-exact-inseparable-lane.md
// A degree-d binary form is stored as coefficients of X^i Y^(d-i).
let count=0;
for(const p of [2,3,5]) for(let d=1;d<=(p===5?4:5);d++) {
  for(let k=1;k<p**(d+1);k++) {
    let t=k;
    const f=Array.from({length:d+1},()=>{const j=t%p;t=(t-j)/p;return BigInt(j)});
    let power=[1n];
    for(let i=0;i<p;i++) {
      const tmp=Array(power.length+d).fill(0n);
      for(let j=0;j<power.length;j++)for(let r=0;r<f.length;r++)tmp[j+r]+=power[j]*f[r];
      power=tmp;
    }
    const supportClasses=new Set(f.flatMap((a,i)=>a?[i%p]:[]));
    let isPower=true;
    for(let i=0;i<power.length;i++) {
      const a=(i%p===0?f[i/p]:0n)-power[i];
      if(a%BigInt(p)!==0n) throw Error("nonintegral carry");
      if(i%p&&(a/BigInt(p))%BigInt(p)!==0n) isPower=false;
    }
    if(isPower!==(supportClasses.size===1)) throw Error([p,d,k].join(" "));
    count++;
  }
}
console.log(count + " binary forms passed");
