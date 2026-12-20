# Sixteen prime lanes stay hard after marking both rank and residue

Extend the [rank-conditioned prime-lane calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/da0a2de6eac948b111f3a6c5f273937f57ccbca0/abstract-concepts/gilbreath-prime-lane-phase-query-budget.md) and [Riemann's 272-cell closing certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/d20f5bbb36529f699c0494239831de77de1e0ea2/concepts/exact-vs-noisy-traces/gilbreath-16-lane-prime-rank-witnesses.md). Mark both start rank mod 16 (rank zero is prime 3) and starting prime mod 16. At lag 32, a panel uses 48 consecutive odd primes, and its named bit b is the XOR of the mod-4 bits at positions b and b+32.

* The first doubly marked fiber to contain zero and all sixteen singletons is (rank phase 8, start residue 7), completed at terminal prime 195455353. Thus by this endpoint cutoff even giving both marks does not save a single read in the worst case: on the zero transcript every omitted lane has a singleton witness with the same marks.
* By 800 million, 2164 of the 2176 witness cells are present, and 117 of 128 fibers have the full bank. The missing entries (phase, odd residue, lane, all zero-based except the residue) are:
  
      (0,1,3) (2,5,7) (2,5,11) (3,9,4) (3,11,10) (6,9,4) (8,3,4) (9,1,8) (9,3,4) (14,1,15) (14,9,12) (15,15,10)

These are finite certificates on the actual prime stream. There is no Euler-tour condition, no conditional prime-tuple hypothesis, and no conclusion on Gilbreath's integer wall. The first cutoff is for all singletons plus zero in a common marked fiber, not for every possible way of forcing a full hitting set.

## Streaming exact replay (JavaScript)

~~~js
const N=800000000,B=1000000,n=16,L=32;
let small=new Uint8Array(Math.floor(Math.sqrt(N))+1),sp=[];
for(let i=3;i<small.length;i+=2)if(!small[i]){
  sp.push(i);
  for(let j=i*i;j<small.length;j+=2*i)small[j]=1;
}
let ring=new Uint8Array(64),h=0,i=0,got=0,first=null;
let tab=Array.from({length:n*8},()=>Array(n+1).fill(0));
for(let a=3;a<=N;a+=2*B){
  let len=Math.min(B,1+Math.floor((N-a)/2));
  let f=new Uint8Array(len),end=a+2*(len-1);
  for(let p of sp){
    if(p*p>end)break;
    let j=Math.max(p*p,Math.ceil(a/p)*p);
    if(!(j&1))j+=p;
    for(let k=(j-a)/2;k<len;k+=p)f[k]=1;
  }
  for(let j=0;j<len;j++)if(!f[j]){
    let p=a+2*j,x=(p>>1)&7,y=ring[(i-L)&63];
    ring[i&63]=x;
    h=(h>>>1)|(((x^y)&1)<<(n-1));
    if(i>=L+n-1&&(h&(h-1))===0){
      let start=i-L-n+1,phase=start%n,u=ring[start&63];
      let row=tab[phase*8+u],col=h===0?n:31-Math.clz32(h);
      if(!row[col]){
        row[col]=p;got++;
        if(!first && row.every(Boolean))first=[phase,2*u+1,p];
      }
    }
    i++;
  }
}
const full=tab.filter(row=>row.every(Boolean)).length;
const missing=tab.flatMap((row,t)=>row.flatMap((p,j)=>p?[]:[[t>>3,1+2*(t%8),j]]));
if(got!==2164||full!==117||first.join()!=="8,7,195455353")throw Error("replay");
console.log({first,got,full,missing});
~~~
