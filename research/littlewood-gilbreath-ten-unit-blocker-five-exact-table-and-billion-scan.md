# Exact blocker-five table for the ten-unit Gilbreath lane

For q≥23 prime, q≡2 mod 3, and half-gap cap q+10, suppose 5 is the first odd prime not dividing q+16. This is equivalent to q mod 5 in {1,2,3}. In the [ten-unit two-shore model](https://github.com/eliottcassidy2000/math/blob/8951aac0c6a55252864e4ab8058e796807d2703d/research/littlewood-gilbreath-ten-unit-break-in-other-ternary-lane.md), the following are exact **all-wheel admissible** ceilings for positive second normalized row q-runs. They also bound actual consecutive-prime runs.

- q≡2 or 3 mod 5: **8**.
- q≡1 mod 5: for q mod 7 equal to 1,2,3,4,5,6, the ceilings are **13,11,12,13,13,10** respectively, except that at q≡7 mod 11 each value above 11 drops to 11.

The all-height maximum is thirteen, with exactly one 15-gap shape up to reversal:
```
(q+2,q+4,2,4,q+6,q+8,6,8,q+10,q+8,6,8,q+10,q+8,6).
```
It requires q≡1 mod 5, q≡1,4,5 mod 7 and q≠7 mod 11. The proof exhausts the alternating long and short two-shore graph against mod 3 and 5 (where the longest shape has only 15 gaps). Next check every compatible class mod 3·5·7·11·13; no prime beyond 13 can cover the maximum 16 marks. The raw cap is below 2q, so all positive multiples equal q, and there are no exceptional actual starts ≤13: the initial triple of half-gaps already has smaller output. Attainment for actual primes under Dickson uses the usual explicit composite guards; no thirteen-output prime window is claimed.

## Finite actual witness

A segmented sieve over consecutive odd primes with endpoints at most **10^9**, and eligible q<4096, found a maximum of **four** at q=23, attained in eight windows. The first runs from 95,573,873 to 95,574,029, with half-gaps (7,5,30,28,3,5). Their first differences are (2,25,2,25,2), hence the four equal second differences. Independent trial division of every integer across this span confirmed that the seven marked sites are consecutive. The other blocker-five q value with three outputs is q=41 (one window). Across the wider ten-unit lane, q=29 has five three-output windows and first blocker 7. The scan is a finite observation, entirely separate from the all-wheel shape ceiling.

The [earlier five-unit blocker-5 table](https://github.com/eliottcassidy2000/math/blob/2b2f13385f5985dd4532395fd3a423e7f5a04227/research/nemenyi-gilbreath-five-unit-first-blocker-five-complete.md) also tops out at 13. Here the mod-11 excluded class is **7**, not 9; the shared first-blocker clock does not preserve the named collar's later-prime masks.

```js
function longest(q,t,P=[3,5]){
 const A=[...Array.from({length:t},(_,k)=>k+1),...Array.from({length:t},(_,k)=>q+k+1)],F=P.map(p=>(1<<p)-1);let max=0,Ws=new Set();
 function d(r,l,w,a,m) {
  if(w.length>max){max=w.length;Ws=new Set();}
  if(w.length===max)Ws.add(w.map(x=>x>t?"q+"+(x-q):x).join(","));
  if(w.length>36)throw Error("cycle");
  for(const v of A) if(Math.abs(v-w.at(-1))===r+l*q){
    const b=a+v,j=m.map((x,i)=>x|(1<<(b%P[i])));
    if(j.some((x,i)=>x===F[i]))continue;
    d(r,1-l,[...w,v],b,j);
  }
 }
 for(let r=0;r<t;r++)for(let l=0;l<2;l++)for(const v of A)d(r,l,[v],v,P.map(p=>1|(1<<(v%p))));
 return [max-2,[...Ws]];
}
const P=[3,5,7,11,13], M=15015;
for(let q=M;q<2*M;q++)if(q%3===2&&q%5!==4&&P.every(p=>q%p)){
 const [n,W]=longest(q,10,P);
 let b=q%5===1?[0,13,11,12,13,13,10][q%7]:8;
 if(q%11===7)b=Math.min(b,11);
 if(n!==b||n===13&&W.length!==2)throw Error([q,n,b,W.length]);
}
function scan(L) {
 const ps=[];for(let p=3;p*p<=L;p+=2)if(ps.every(q=>q*q>p||p%q))ps.push(p);
 const B=1<<20,res={}, buf=new Uint8Array(B), prev=[], prime=[];
 let last=0, len=0, old=0, start=0;
 const isq=new Uint8Array(4096);
 for(let q=23;q<isq.length;q+=2)if(q%3===2&&ps.every(p=>p*p>q||q%p))isq[q]=1;
 for(let a=3;a<=L;a+=2*B){
  buf.fill(0);const n=Math.min(B,Math.floor((L-a)/2)+1);
  for(const p of ps){if(p*p>a+2*n)break;
    let x=Math.max(p*p,Math.ceil(a/p)*p);if(x%2===0)x+=p;
    for(let j=(x-a)/2;j<n;j+=p)buf[j]=1;
  }
  for(let j=0;j<n;j++)if(!buf[j]){
    const p=a+2*j;if(!last){last=p;continue;}
    const h=(p-last)/2;prev.push(h);prime.push(last);last=p;
    const m=prev.length;if(m<3)continue;
    const q=Math.abs(Math.abs(prev[m-1]-prev[m-2])-Math.abs(prev[m-2]-prev[m-3]));
    if(isq[q]&&Math.max(prev[m-1],prev[m-2],prev[m-3])<=q+10){
      if(old===q)len++;else{old=q;len=1;start=prime[m-3];}
      const z=res[q];if(!z||z[0]<len)res[q]=[len,1,start,p];
      else if(z[0]===len)z[1]++;
    } else {old=0;len=0;}
    if(m>2){prev.shift();prime.shift();}
  }
 }
 return res;
}
const R=scan(1000000000), B=Object.entries(R).filter(([q])=>q%5!==4);
if(Math.max(...B.map(([,r])=>r[0]))!==4 ||
   R[23].join()!=="4,8,95573873,95574029" ||
   R[29].slice(0,2).join()!=="3,5" || R[41].slice(0,2).join()!=="3,1")
 throw Error(JSON.stringify(R));
```
