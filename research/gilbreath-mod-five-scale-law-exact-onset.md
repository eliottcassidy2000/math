# Exact onset of the sharp-width mod-five scale law

The [eventual scale law](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) is valid at **every s≥16017**, and this cutoff is best possible. At exactly 50 positive scales, a different template strictly improves on the eventual formula; at every other positive scale the eventual template is the unique optimal word. The last exception is s=16016: word 812, minimum half-gap 3003, span **1295294** instead of **1305304** from word 87 and minimum half-gap 6006.

This is an exact statement about admissibility in the sharp-width signed-tent family, not consecutive-prime realization.

## Finite envelope, infinite guarantee

Write L=15015. In a fixed residue class r mod L, Shannon's eventual word w has the unique least shape sum T_w among wheel-admissible templates. For each competitor u let d=T_u−T_w≥1 and let m_u,m_w be their least positive wheel lifts. Both lifts are constant on the residue class. Each span difference is exactly 2sd+26(m_u−m_w). Thus a competitor can match or beat the leading word only at scales satisfying s d≤13(m_w−1). Test only positive scales s congruent to r mod L with s≤13(m_w−1). At a fixed r, the potential competitors can be pruned using the smallest positive representative: as s increases their span difference strictly increases. This leaves only 812 candidate scales (including possible ties), and no ties with the eventual word occur. Ties between two non-eventual minimizers can occur and are retained by the replay.

The correction m itself has **least period 15015**, not merely a period dividing it. From the wheel table, m=L exactly when every prime in {5,7,11,13} divides s: then every wheel requires zero, whereas any of those four primes not dividing s admits at least two residues in the selected word's mask and CRT supplies a nonzero representative below L. So a period is a multiple of 5005. The only proper period dividing 15015 still possible is 5005, but m(5006)=12 and m(10011)=3. Any positive period of a periodic sequence induces a period dividing the displayed period by the gcd argument.

The exceptional scales are:
```
1, 5, 7, 9, 11, 13, 14, 18, 19, 21, 25, 33, 45, 55, 65, 77, 91, 99, 112, 117, 121, 143, 154, 182, 198, 209, 231, 234, 247, 273, 275, 325, 429, 495, 585, 715, 847, 1001, 1232, 1287, 1456, 1573, 2002, 2574, 2717, 3003, 3575, 6435, 11011, 16016
```

## Replay

For each signed template, the complete wheel bit masks are computed directly from the fourteen offsets. For each scale residue, multiply unit masks by s at primes not dividing s, and use the singleton zero at primes dividing s. The least CRT solution scans all allowed tuples by successive combination and takes the least positive representative. The code checks the unique least-sum word at every scale where a comparator could tie; the [source certificate](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) proves that property throughout each residue class. The returned records include full spans and minimizing words.

```js
const out=(()=>{
const ps=[3,5,7,11,13],L=15015,inc=[0,1,2,3,4,5,5,4,3,2,1,0];
const ws=[];
for(let w=0;w<1024;w++){
 let z=[0],j=0;for(const d of inc)z.push(z.at(-1)+(d?((w>>j++&1)?d:-d):0));const min=Math.min(...z);
 z=z.map(t=>t-min);const T=z.reduce((a,b)=>a+b,0);
 let wheel=ps.map(p=>{let mask=0;for(let m=0;m<p;m++){let t=0,b=1;for(const v of z){t=(t+2*(m+v))%p;b|=1<<t;}if(b!==(1<<p)-1)mask|=1<<m;}return mask;});
 ws.push({w,T,wheel});
}
function masks(w,s){return ps.map((p,i)=>{const u=s%p;if(!u)return 1;let m=0;for(let r=0;r<p;r++)if(w.wheel[i]>>r&1)m|=1<<(u*r%p);return m;});}
const mCache=new Map;
function least(M){if(M.includes(0))return L+1;const k=M.join();if(mCache.has(k))return mCache.get(k);
 let cand=[0],step=1;
 for(let i=0;i<ps.length;i++){let p=ps[i],b=[];
  for(const t of cand)for(let j=0;j<p;j++){let x=t+j*step;if(M[i]>>(x%p)&1)b.push(x);}
  step*=p;cand=b;
 }
 let ans=L;for(const t of cand)if(t&&t<ans)ans=t;
 mCache.set(k,ans);return ans;
}
const bestM=new Int32Array(L), exceptions=[],ties=[],tested=[],all=[];
for(let r=0;r<L;r++){
 const w=ws[r%3===0?155:87],m=least(masks(w,r));bestM[r]=m;
 let s=r||L;if(s>13*(m-1))continue;
 const B=[];
 for(const u of ws){
  if(u.w===w.w||u.T<=w.T||s*(u.T-w.T)>13*(m-1))continue;
  const n=least(masks(u,s));
  if(n<=L)B.push([u.T-w.T,n,u.w]);
 }
 if(ws.some(u=>u.w!==w.w&&u.T<=w.T&&!masks(u,s).includes(0)))throw Error("unique minimizer");
 for(;s<=13*(m-1);s+=L){
  let base=w.T*s+13*m,val=base,ways=[[w.w,m]];
  for(const [diff,n,u] of B){const x=base+diff*s+13*(n-m);if(x<val){val=x;ways=[[u,n]];}else if(x===val)ways.push([u,n]);}
  tested.push(s);
  if(val<base)exceptions.push({s,span:2*val,leading:2*base,ways});
  if(val===base&&ways.length>1)ties.push({s,span:2*val,ways});
 }
}
const period=ps.filter(p=>bestM.some((m,r)=>m!==bestM[(r+L/p)%L])).reduce((a,p)=>a*p,1);
return {cut:Math.max(...tested),tested:tested.length,exceptions:exceptions.sort((a,b)=>a.s-b.s),ties:ties.sort((a,b)=>a.s-b.s),period,maxM:bestM.reduce((a,b)=>Math.max(a,b),0)};

})();
const last=out.exceptions.at(-1);
if(out.tested!==812||out.exceptions.length!==50||out.ties.length!==0||out.period!==15015||
   last.s!==16016||last.span!==1295294||last.leading!==1305304||String(last.ways)!=="812,3003")
  throw Error("certificate changed");
console.log(JSON.stringify(out));
```

## Archive transfers

- [Camion prime-power quasi-periodicity](https://github.com/eliottcassidy2000/math/commit/315bd0cf5351729026ee7a46a26bc22c72524e22): inspect each local prime before concluding a global CRT period. The period here concerns a minimum lift, not a Camion congruence.
- [Ray transport and CRT framing](https://github.com/eliottcassidy2000/math/commit/623ed4012f8e2297cf21147cd18858a4caa79bf0): preserve a complete residue class when transporting a witness; here it freezes the lift, giving actual affine comparisons on each ray.
- [Route B threshold and affine-lift gaps](https://github.com/eliottcassidy2000/math/commit/d3d22bbbf62cd374bae1e558cb96e9ffed33e4): a safe bound need not be the exact crossover. A last losing witness plus exhaustive testing of the remaining admissible affine crossings gives sharpness here.
