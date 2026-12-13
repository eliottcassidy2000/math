// Run with Node.js; no dependencies. Expected output: 1800.
const vp=x=>x===0?Infinity:Math.clz32(x&-x)^31;
const ev=(a,mask)=>{const all=[];let b=a.slice();for(let t=1,k=0;t<a.length;t++){b=b.slice(1).map((x,j)=>(b[j]-x)*(mask>>k++&1?-1:1));all.push(b)}return b[0]};
let tests=0;
for(let d=1;d<=4;d++){
 let nn=d*(d+1)/2;
 for(let seed=0;seed<90;seed++){
  let a=Array.from({length:d+1},(_,i)=>((Math.imul((seed+12)*1109+i*43,2654435761)>>>((i+seed)%19))%33)-16);
  let f=Array.from({length:1<<nn},(_,q)=>ev(a,q));
  for(let t=1,h=0;t<=d;t++) for(let j=0;j<=d-t;j++,h++){
   let v=Math.min(...a.slice(j,j+t+1).map(x=>vp(x-a[j])));
   let b=0;if(isFinite(v))for(let u=0;u<=t;u++)if((u&t)===u)b^=((a[j+u]-a[j])>>v)&1;
   let expect=1+v+1-b+Number(!!(j&(d-t-j)));
   let got=Infinity; for(let q=0;q<f.length;q++)got=Math.min(got,vp(f[q]-f[q^(1<<h)]));
   if(got!==expect)throw Error(JSON.stringify({a,t,j,got,expect}));tests++;
  }
 }
}
console.log(tests);
