const allowed=(q,p)=>p-new Set(q.map(x=>(x%p+p)%p)).size;
const tent=[0,1,2,3,4,5,5,4,3,2,1,0], primes=[3,5,7,11,13];
const offsets=g=>{const q=[0];for(const x of g)q.push(q.at(-1)+2*x);return q;};
const ledger=primes.map(p=>[p,0,0]);let best=Infinity,seen=[];
for(let w=0;w<1024;w++){
 const k=[0];
 for(let i=0;i<12;i++)k.push(k.at(-1)+((w>>(i-1))&1?1:-1)*tent[i]);
 let works=true;
 for(const row of ledger){const [p]=row;let n=0;
  for(let h=0;h<p;h++)n+=allowed(offsets(k.map(x=>x+h)),p);
  row[1]+=+(n>0);row[2]+=n;works&&=n>0;
 }
 if(!works)continue;
 for(let h=1;h<=15015;h++){
  const g=k.map(x=>x-Math.min(...k)+h),q=offsets(g);
  if(!primes.every(p=>allowed(q,p)))continue;
  if(q.at(-1)<best){best=q.at(-1);seen=[];}
  if(q.at(-1)===best)seen.push([w,g]);
  break;
 }
}
console.log(ledger,{best,seen});
const L=Number(process.argv[2]||100000000), sieve=new Uint8Array((L>>1)+1);
for(let p=3;p*p<=L;p+=2)if(!sieve[p>>1])
 for(let n=p*p;n<=L;n+=2*p)sieve[n>>1]=1;
let pp=[],anchors=0,hits=[];
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
for(let p=3;p<=L;p+=2)if(!sieve[p>>1]){
 pp.push(p);if(pp.length<14)continue;if(pp.length>14)pp.shift();
 if(pp[1]-pp[0]!==pp[2]-pp[1]||pp[12]-pp[11]!==pp[13]-pp[12])continue;
 anchors++;
 const h=diff(pp).map(x=>x/2), x=diff(h);
 if(x.slice(1,-1).includes(0))continue;
 const z=diff(x),v=[];
 for(let i=0;i<z.length;){
  let j=i+1;while(j<z.length&&z[j]===z[i])j++;
  if(z[i]&&x[j]!==x[i])v.push((x[j]-x[i])/z[i]);
  i=j;
 }
 if(v.length&&v.every(c=>c%5===0))hits.push(pp.slice());
}
console.log({L,anchors,hits});
