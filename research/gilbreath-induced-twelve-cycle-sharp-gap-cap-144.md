# The induced twelve-site guard cap is exactly 144

Extending the [projected-shore census](https://github.com/eliottcassidy2000/math/blob/024bb47a1215ecf90f291e4fae78fe989b3c9fed/research/gilbreath-induced-ten-cycle-prime-sieve-and-twelve-site-bound.md) through half cap 74 finds exact minimum **half-gap 72** (ordinary prime gap **144**) and exactly one all-wheel admissible word up to reversal:
```
0, 12, 18, 36, 90, 162, 227, 257, 305, 323, 335, 341
```
Its half-span is 341 and its half-gaps are 12,6,18,54,72,65,30,48,18,12,6. The complete eligible guard graph is the single cycle
```
0,227,36,305,12,323,90,341,162,335,18,257,0.
```
Its 12 edge lengths are all distinct primes greater than 341/2, and there are no other eligible edges. The omitted residues at 3,5,7 are 1,4,2 respectively; at 11 it misses 6,9,10. This attains the [independent lower bound at 144](https://github.com/eliottcassidy2000/math/blob/a8a2b8265e52fef28c179e393d6669b4a462f393/research/gilbreath-induced-twelve-cycle-forced-middle-gap-bound-144.md). For consecutive primes the construction is only conditionally sharp under Dickson, by the standard CRT preblocking of unwanted sites. If the window starts at 3 its half-span is 19 and it has fewer than twelve candidate guard primes.

Neither orientation of the sharp word gives even a prime **tuple** ending by 10⁹, before requiring consecutiveness. The starting phases modulo 210 are 157 and 1, respectively; after screening through 67 there are 5,605 and 5,672 starts, none prime at all twelve sites. Small starts are checked separately against the actual initial consecutive windows.

## Replay

The geometric scan retains a right endpoint only when it sees exactly two left endpoints in the eligible graph. The additional degree availability test is a safe pruning step: if the union of all eligible columns and the forced end cannot give some left site degree two, no subset can. The search uses reversal to arrange right shore width at most left shore width. Updating the best bound never discards any later candidate at the optimum.
```js
function scan(k,cap){
 const maxH=(2*k-1)*cap,pr=new Uint8Array(maxH+1);pr.fill(1,2);
 for(let p=2;p*p<=maxH;p++)if(pr[p])for(let q=p*p;q<=maxH;q+=p)pr[q]=0;
 const P=[3,5,7,11,13,17].filter(p=>p<=2*k);
 const V=[0],sel=[],out=[];let best=cap,tested=0,banks=0,scanned=0;
 function left(i,m){
 if(i<k){for(let g=6;g<=best;g+=6){V.push(V.at(-1)+g);left(i+1,Math.max(m,g));V.pop();}return;}
 if(m>best)return;
 const L=V.at(-1),total=(1<<k)-1;
 const minimum=19;
 for(let H=Math.max(minimum,2*L+1,L+1+6*(k-1));H<=2*L+best;H++){
  if(H%6!==1&&H%6!==5)continue; // require R<=L to select one orientation
  const h=H>>1;
  let end=0,deg=0;
  for(let i=0;i<k;i++)if(H-V[i]>h&&pr[H-V[i]]){end|=1<<i;deg++;}if(deg!==2)continue;
  let lo=Math.max(h+1,H-L),hi=L+best,cols=[];
  lo+=((H-lo)%6+6)%6;
  if(lo>hi)continue;
  // rightmost H is forced; enumerate all other columns that have exactly two edges.
  for(let y=lo;y<H;y+=6){let m=0,d=0,A=-1,B=-1;
    for(let j=0;j<k;j++)if(y-V[j]>h&&pr[y-V[j]]){
      m|=1<<j;if(d===0)A=y-V[j];if(d===1)B=y-V[j];if(++d>2)break;
    }
    if(d===2)cols.push([y,m,A,B]);
  }
  if(cols.length<k-1)continue; const avail=Array(k).fill(0);for(let i=0;i<k;i++)avail[i]=(end>>i)&1;for(const x of cols) for(let i=0;i<k;i++)avail[i]+=(x[1]>>i)&1;if(avail.some(x=>x<2))continue;
  banks++;
  const degs=Array(k).fill(0),used=new Set(),adj=Array(k).fill(0);
  for(let j=0;j<k;j++)if(end>>j&1){degs[j]++;used.add(H-V[j]);adj[j]|=end^(1<<j);}
  function go(i,kLeft,prev,mx){
    if(kLeft===0){
      if(H-prev>best)return;if(degs.some(x=>x!==2))return;
      let seen=1;for(let j=0;j<k;j++)for(let t=0;t<k;t++)if(seen>>t&1)seen|=adj[t];
      if(seen!==total)return;
      const v=[...V,...sel,H],M=Math.max(mx,H-prev);
      if(P.some(p=>new Set(v.map(x=>x%p)).size===p))return;
      if(M>best)return;if(M<best){best=M;out.length=0;}
      out.push({gaps:v.slice(1).map((x,i)=>x-v[i]),v,H});return;
    }
    for(;i<=cols.length-kLeft;i++){const [y,m,a,b]=cols[i],gap=y-prev;
      if(gap>best)break;if(H-y>kLeft*best||used.has(a)||used.has(b))continue;
      let l=0,r=k-1;while(!(m>>l&1))l++;while(!(m>>r&1))r--;
      if(degs[l]===2||degs[r]===2||(adj[l]>>r&1))continue;
      degs[l]++;degs[r]++;adj[l]|=1<<r;adj[r]|=1<<l;used.add(a);used.add(b);sel.push(y);tested++;
      go(i+1,kLeft-1,y,Math.max(mx,gap));
      sel.pop();used.delete(a);used.delete(b);adj[l]^=1<<r;adj[r]^=1<<l;degs[l]--;degs[r]--;
    }
  }
  go(0,k-1,L,m);
  scanned++;
 }
 }
 left(1,0);return {k,cap,best,out,tested,banks,scanned};
}

const out=scan(6,74);
if(out.best!==72||out.out.length!==1||out.out[0].v.join()!=="0,12,18,36,90,162,227,257,305,323,335,341")throw out;
console.log(out);
```

The prime scan uses the same CRT wheel and Miller–Rabin bases as the predecessor (valid deterministically below 10⁹); any passing tuple is independently checked by trial division. The small-start branch checks consecutive windows, not arbitrary selected tuples starting at one of the wheel primes. For the stronger prime-tuple statement at those small starts, also test all odd s≤67 directly, without a CRT screen.
```js
function check(off){
const H=682,B=10**9,P=[];for(let j=2;j<=67;j++)if(!P.some(p=>p*p<=j&&j%p===0))P.push(j);
function trial(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function prime(n){
 if(n<2)return false;for(const p of P){if(n===p)return true;if(n%p===0)return false;}
 let N=BigInt(n), d=N-1n,s=0;while(!(d&1n)){d/=2n;s++;}
 for(let a of [2n,3n,5n,7n,11n]){let b=1n,k=d;for(;k;k/=2n,a=a*a%N)if(k&1n)b=b*a%N;
  if(b===1n||b===N-1n)continue;let Q=false;for(let i=1;i<s;i++){b=b*b%N;if(b===N-1n){Q=true;break;}}
  if(!Q)return false;
 }return true;
}
const R=Array.from({length:210},(_,r)=>r).filter(r=>off.every(z=>[2,3,5,7].every(p=>(r+z)%p))),Q=P.filter(p=>p>7);
const output=[];
for(const r of R){
 const a=Q.map(p=>Uint8Array.from({length:p},(_,t)=>+off.every(z=>(r+210*t+z)%p)));
 let h=1,v=[0];for(let i=0;i<4;i++){const p=Q[i],w=[];for(const s of v)for(let t=s;t<h*p;t+=h)if(a[i][t%p])w.push(t);h*=p;v=w;}
 let screened=0,tuple=0,closest=null;const exact=[];
 for(const s of v)for(let t=s;t<=Math.floor((B-H-r)/210);t+=h){
  const n=210*t+r;if(n<=67)continue;let j=4;for(;j<Q.length&&a[j][t%Q[j]];j++);
  if(j!==Q.length)continue;screened++;if(!off.every(x=>prime(n+x))||!off.every(x=>trial(n+x)))continue;tuple++;
  let extra=0;for(let x=2;x<H;x+=2)if(!off.includes(x)&&prime(n+x)&&trial(n+x))extra++;
  if(extra===0)exact.push(n);if(closest===null||extra<closest[0])closest=[extra,n];
 }
 output.push([r,screened,tuple,closest,exact]);
}
const z=[];for(let x=3;x<=749;x+=2)if(trial(x))z.push(x);const small=[];
for(let i=0;i+11<z.length&&z[i]<=67;i++)if(off.every((x,j)=>z[i+j]===z[i]+x))small.push(z[i]);
return {off,output,small};}

const a=[0,24,36,72,180,324,454,514,610,646,670,682];
for(const off of [a,a.map(x=>682-x).reverse()]){
 console.log(check(off));
 function p(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
 for(let s=3;s<=67;s+=2)if(off.every(z=>p(s+z)))throw {smallTuple:s,off};
}
```
Wheel admissibility is not occurrence, and the finite absence at the optimal cap says nothing about larger caps or about the leading Gilbreath entry.