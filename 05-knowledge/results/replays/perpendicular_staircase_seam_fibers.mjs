// Verify the anti-diagonal fiber decoder and its two-mask intersection.
function* permutations(x,k=0){if(k===x.length){yield x.slice();return}for(let i=k;i<x.length;i++){[x[k],x[i]]=[x[i],x[k]];yield* permutations(x,k+1);[x[k],x[i]]=[x[i],x[k]];}}
const fib=[0,1];for(let i=2;i<20;i++)fib[i]=fib[i-1]+fib[i-2];
let boards=0,cases=0,groups=0;
for(let n=1;n<=8;n++){
 const I=Array.from({length:n},(_,i)=>i),pool=[];
 for(const p of permutations(I.slice())){
  boards++;
  const C=I.map(i=>I.map(j=>p.slice(i+1).filter(t=>t<j).length));
  const R=p.map(j=>n-1-j);
  pool.push({C,R});
 }
 const all=(1<<(n-1))-1;
 const masks=n<=6?Array.from({length:all+1},(_,i)=>i):[0,all,all&0x55,all&0x2a,all>>>1];
 const both=(n>1&&n%2)?1<<((n-1)/2):0;
 if(!masks.includes(both))masks.push(both);
 for(const mask of masks)for(const modulus of [0,2,3,5]){
  const counts=new Map(),want=new Map();
  for(const {C,R} of pool){
   const key=C.flatMap((row,i)=>row.filter((_,j)=>!(i<n-1&&j===n-1-i&&(mask>>i&1))).map(v=>modulus?v%modulus:v)).join(",");
   let active=I.map(i=>R[i]===i||(Math.abs(R[i]-i)===1&&R[R[i]]===i&&(mask>>Math.min(i,R[i])&1)));
   let m=1,run=0;
   for(let i=0;i<n;i++){
     if(active[i]){
       if(i>0&&active[i-1]&&(mask>>(i-1)&1))run++;
       else {m*=fib[run+1];run=1;}
     }else {m*=fib[run+1];run=0;}
   }
   m*=fib[run+1];
   counts.set(key,(counts.get(key)||0)+1);
   if(want.has(key)&&want.get(key)!==m)throw Error("nonuniform predicted type within a fiber");
   want.set(key,m);cases++;
  }
  for(const [k,c] of counts)if(c!==want.get(k))throw Error(JSON.stringify({n,mask,modulus,c,w:want.get(k)}));
  if(mask===all&&Math.max(...counts.values())!==fib[n+1])throw Error("bad sharp Fibonacci");
  if(mask===both&&Math.max(...counts.values())!==((n>1&&n%2)?2:1))throw Error("bad two-mask bound");
  groups+=counts.size;
 }
}
console.log({boards,cases,groups});
