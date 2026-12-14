
"use strict";
function apex(a) {
  for(let d=a.length-1;d;d--) for(let j=0;j<d;j++) a[j]=Math.abs(a[j]-a[j+1]);
  return a[0];
}
const code=(n,s)=>Array.from({length:s+1},(_,i)=>i).filter(i=>((s-i)&(n+s))===s-i);
let checked=0;
for(let s=0;s<=7;s++) for(let n=0;n<=20;n++){
  const ids=code(n,s), masses=[0,0,0], N=3**(s+1);
  for(let k=0;k<N;k++){
    let z=k, x=[];
    for(let i=0;i<=s;i++,z=Math.floor(z/3))x.push(z%3);
    const xor=ids.reduce((y,i)=>y^(x[i]&1),0);
    const scaled=ids.reduce((y,i)=>y^Number(x[i]===2),0);
    const want=xor+2*Number(x.every(v=>v%2===0)&&scaled);
    const got=apex(Array(n).fill(0).concat(x));
    if(got!==want) throw Error(JSON.stringify({n,s,x,got,want}));
    masses[got]+=x.reduce((a,b)=>a*[3,4,1][b],1);
    checked++;
  }
  const h=ids.length;
  if(masses[1]*2!==8**(s+1)) throw Error("fair projection");
  if(2*masses[2]!==4**(s+1)-4**(s+1-h)*2**h)throw Error("weighted two");
}
function pop(x){let i=0;while(x){x&=x-1n;i++;}return i;}
let pairs=0;
for(let r=0;r<=14;r++){
  const s=1n<<BigInt(r);
  for(let j=0n;j<31n;j++){
    const n=j*1717n+315n;
    const formula=m=>(2**pop(m%s))+Number(((m+s)&s)!==0n);
    const direct=m=>{let k=0;for(let i=0n;i<=s;i++)if((i&(m+s))===i)k++;return k;};
    const a=direct(n), b=direct(n+s);
    if(a!==formula(n)||b!==formula(n+s)||Math.abs(a-b)!==1)throw Error("phase");
    pairs++;
  }
}
console.log({checked,pairs});
