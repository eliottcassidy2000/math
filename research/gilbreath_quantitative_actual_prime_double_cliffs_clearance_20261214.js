// Checks the sparse composite-address mask, not the Maynard conclusion.
const b=[0,30,90],k=b.length,H=b.at(-1);
for(const B of [1000,4000,16000]){
 const bound=20*B, good=new Uint8Array(bound+1).fill(1);good[0]=good[1]=0;
 for(let p=2;p*p<=bound;p++)if(good[p])for(let n=p*p;n<=bound;n+=p)good[n]=0;
 const primes=[];for(let p=2;p<=bound;p++)if(good[p])primes.push(p);
 let survivors=Array.from({length:2*B+H+1},(_,i)=>i-B).filter(v=>!b.includes(v));
 const mod=(v,p)=>(v%p+p)%p, picks=[];
 for(const p of primes){if(p>B)break;if(p<=k)continue;const disallowed=new Set(b.map(v=>mod(v,p)));
  const freq=new Int32Array(p);for(const v of survivors)freq[mod(v,p)]++;
  let r=-1;for(let a=0;a<p;a++)if(!disallowed.has(a)&&(r<0||freq[a]>freq[r]))r=a;
  survivors=survivors.filter(v=>mod(v,p)!==r);picks.push([p,r]);
 }
 const remaining=survivors.length, last=primes.filter(p=>p>3*B);
 if(remaining>last.length)throw Error("insufficient final primes");
 survivors.forEach((r,i)=>picks.push([last[i],mod(r,last[i])]));
 if(b.some(v=>picks.some(([p,r])=>mod(v,p)===r)))throw Error("candidate was killed");
 for(let v=-B;v<=H+B;v++)if(!b.includes(v)&&!picks.some(([p,r])=>mod(v,p)===r))throw Error("uncovered");
 console.log({B,remaining,logModulus:picks.reduce((s,[p])=>s+Math.log(p),0)});
}
