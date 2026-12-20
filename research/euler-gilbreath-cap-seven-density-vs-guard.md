# Cap-seven marked-phase density versus conditional adjacency

For each nine-transition word let A be its 13 marked offsets. Through the common span 110 the exact marked-compatible phase count is the product over primes p of p minus the number of distinct marked residues. Above 110 every extra factor is p-13, so the phase rankings persist. The actual record's reversal pair has 638400000/1277837689 of all word-phase pairs (~49.96%) and is 3.15 times as compatible as the 724272427242 pair despite having the highest conditional hole-failure coefficient in the published pure-death comparison. The marked-compatible ranking also ranks the singular series, not observed prime frequency.

```js
const data=[{"w":"376515451545","l":102,"n":"47873540569979828029997677805568000000"},{"w":"376515451567","l":110,"n":"273379208908178635256034754560000000000"},{"w":"765154515451","l":98,"n":"23874596855678251900674166593945600000"},{"w":"765154515673","l":110,"n":"273379208908178635256034754560000000000"},{"w":"651545154515","l":94,"n":"35881021169198445877354561536000000000"},{"w":"515451545156","l":94,"n":"35881021169198445877354561536000000000"},{"w":"154515451567","l":98,"n":"23874596855678251900674166593945600000"},{"w":"545154515673","l":102,"n":"47873540569979828029997677805568000000"},{"w":"724272427242","l":90,"n":"86710129713907775131945676046336000000"},{"w":"724272427246","l":98,"n":"79484285571082127204283536375808000000"},{"w":"242724272427","l":90,"n":"86710129713907775131945676046336000000"},{"w":"642724272427","l":98,"n":"79484285571082127204283536375808000000"}];
const ps=[];for(let p=2;p<=110;p++)if(ps.every(q=>p%q))ps.push(p);
for(const {w,l,n} of data){const a=[0];for(const d of w)a.push(a.at(-1)+2*+d);
 const t=ps.reduce((x,p)=>x*BigInt(p-new Set(a.map(j=>j%p)).size),1n);
 if(a.at(-1)!==l||t!==BigInt(n))throw Error(w);
}
const top=BigInt(data.find(x=>x.w==="765154515673").n);
const tot=data.reduce((s,x)=>s+BigInt(x.n),0n);
if(2n*top*1277837689n!==tot*638400000n)throw Error("pool");
```
