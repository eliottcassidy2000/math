// Replay cached zero-bank corrections with one possible wrong answer.
// Audits/search reads use the verified truth (majority in the theorem).
let trials=0, contacts=0;
for(const mask of [3,5,7,9,11,13,15,17,19,27,31]){
 const n=11, degree=Math.floor(Math.log2(mask));
 function mod(a){
  for(let j=30;j>=degree;j--) if((a>>>j)&1) a^=mask<<(j-degree);
  return a;
 }
 let q=1, T=0;
 do { q=mod(q<<1); T++; if(T>512) throw Error("period"); } while(q!==1);
 const bit=(x,i)=>i<0?0:(x>>>i)&1;
 function inverse(c){
  let x=0;
  for(let j=0;j<n;j++){
   let y=bit(c,j);
   for(let k=1;k<=degree;k++) if((mask>>>k)&1) y^=bit(x,j-k);
   x|=y<<j;
  }
  return x;
 }
 function weight(v){
  let w=0; while(v){v&=v-1;w++;} return w;
 }
 const bank=Array.from({length:n},(_,i)=>[i,i]).flat();
 for(let c=0;c<(1<<n);c++){
  if(weight(c)>3) continue;
  const f=inverse(c);
  for(let err=-1;err<bank.length;err++){
   let found=0,pos=0;
   const cache=[];
   for(;;){
    const correction=inverse(found);
    let u=cache.findIndex(({i,y})=>y!==bit(correction,i));
    while(u<0&&pos<bank.length){
     const i=bank[pos], y=bit(f,i)^(pos===err?1:0);
     cache.push({i,y}); if(y!==bit(correction,i)) u=cache.length-1;
     pos++;
    }
    if(u<0) break;
    const i=cache[u].i;
    cache[u].y=bit(f,i);
    if(!(bit(f,i)^bit(correction,i))) continue;
    const residual=f^correction, start=i%T;
    let lo=-1,hi=Math.floor(i/T);
    while(hi-lo>1){
     const mid=Math.floor((lo+hi)/2);
     if(bit(residual,start+mid*T)) hi=mid; else lo=mid;
    }
    let j=Math.max(0,start+lo*T+1), end=start+hi*T;
    while(j<=end&&bit(c^found,j)===0) j++;
    if(j>end) throw Error("localization");
    found^=1<<j;
   }
   if(found!==c) throw Error(JSON.stringify({mask,c,found,err}));
   trials++; contacts+=weight(c);
  }
 }
}
if(trials!==58696||contacts!==155848) throw Error("census totals");
console.log({trials,contacts});
