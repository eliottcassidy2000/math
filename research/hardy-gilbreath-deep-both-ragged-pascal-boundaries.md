# Both ragged boundaries raise the depth-8,388,608 budget to 45,535

The genuine prime prefix through **151,420,231** guarantees at least **45,535 odd half-gap drivers at depth 8,388,608 or later**, on every later right edge, even after arbitrary positive integral half-gap completions. This raises [the three-block guarantee on the identical anchor](https://github.com/eliottcassidy2000/math/blob/f99ad96caf38081f63f8b14036f90e7718ae42f3/research/gilbreath-deep-three-block-pascal-and-finite-phase-lemma.md) of 36,451. No earlier driver of height at most **45,536** can dominate its suffix. This is a bound on the available charge, not on the actual next gap, or on deeper or taller drivers.

## Transfer to the shifted parity row

Let b be the forward parity tape of half-gaps starting at 3→5 and let T=2^23. On any finite continuation, the right edge of D^T b consists exactly of the original right-edge parities from depth T onward. The characteristic-two identity D^T=1+shift^T means the genuine prefix fixes the first 131,071 entries of D^T b, using exactly T+131,071 true half-gaps. Reverse those fixed entries before forming the aligned windows. The 131,071-bit transformed anchor can be read as seven whole blocks of size 16,384 and both incomplete boundary blocks at each alignment. Apply [the weighted Newton result for the two ragged boundaries](https://github.com/eliottcassidy2000/math/blob/433275722818fe8401e3502b0b984af6db12f1f5/research/hardy-gilbreath-both-ragged-pascal-boundaries.md), including its shared high addressing phase and the constraint on the incomplete preceding block. The minimum relaxed count over 16 high phases and all low alignments is 45,535, with minimizing offset 7,542 at high phase 10. The upper-half-gap wall inequalities may use this depth band irrespective of later parity or primality.

## Exact replay

The sieve is bit-packed and uses no unverified prime data. The code checks the sliding coefficient update against direct recomputation at sampled offsets; the numerical minimization uses every offset.

```js
function pas(a){for(let b=1;b<a.length;b*=2)for(let i=0;i<a.length;i++)if(i&b)a[i]^=a[i-b];}
function cost(c0,c1,j){
 if(j===c0.length)return c0.reduce((a,b,i)=>a+Math.min(b,c1[i]),0);
 if(!j)return c0.reduce((a,b)=>a+b,0);
 let n=c0.length,h=n/2,o=new Int32Array(h),p=new Int32Array(h);
 if(j<=h){for(let i=0;i<h;i++){o[i]=c0[i]+c0[i+h];p[i]=c1[i]+c1[i+h];}}
 else{for(let i=0;i<h;i++){o[i]=Math.min(c0[i]+c0[i+h],c1[i]+c1[i+h]);p[i]=Math.min(c0[i]+c1[i+h],c1[i]+c0[i+h]);}}
 return cost(o,p,j<=h?j:j-h);
}

function bothDeep(P,J,Q,anchor=4*P,limit=500000,force=false){

 const T=1<<23,N=T+2*anchor-1;
 const sieve=new Uint8Array((limit>>>4)+1);
 const hit=x=>(sieve[x>>>4]>>((x>>>1)&7))&1;
 for(let p=3;p*p<=limit;p+=2)if(!hit(p))for(let j=p*p;j<=limit;j+=2*p)sieve[j>>>4]|=1<<((j>>>1)&7);
 const bword=new Uint8Array(N);let walked=0,prev=3;
 for(let p=5;p<=limit&&walked<N;p+=2)if(!hit(p)){bword[walked++]=((p-prev)/2)&1;prev=p;}
 if(walked!==N)throw Error("raise sieve");
 const g=Uint8Array.from({length:2*anchor-1},(_,k)=>{const i=2*anchor-2-k;return bword[i]^bword[i+T];});
 const nstates=1<<J;
 if(J*P+P-1>g.length)throw Error("anchor too short");
 function tables(J){const nstates=1<<J; const C=[];
 for(let h=0;h<Q;h++){
   const left=(1<<Math.min(J,Q-h))-1,right=(nstates-1)^left;
   const pats=Array.from({length:Q},(_,v)=>{
     let x=0;for(let i=0;i<J;i++)if((((h+i)%Q)&v)===v)x|=1<<i;return x;
   });
   const D=Array.from({length:Q+1},(_,skip)=>{
     const d=new Uint8Array(nstates).fill(100);d[0]=0;
     const opts=[...new Set([...pats,...pats.map(u=>u&left),...pats.map(u=>u&right)])];
     for(const u of opts){const e=d.slice();for(let i=0;i<nstates;i++)d[i]=Math.min(e[i],1+e[i^u]);}
     for(const u of pats.slice(0,skip)){const e=d.slice();for(let i=0;i<nstates;i++)d[i]=Math.min(e[i],e[i^u]);}
     return d;
   });C.push(D);
 }
 return C;}
 const C=tables(J), E=tables(J+1);


 const L=tables(J+2).map(d=>d[0]), R=tables(J+3).map(d=>d[0]);
 const a=new Uint16Array(P), c=new Uint16Array(P);
 function read(s){
   const b=new Uint16Array(P), z=new Uint16Array(P);
   for(let i=P-s;i<P;i++)z[i]=g[i-(P-s)];
   for(let j=0;j<=J;j++)for(let i=0;i<P;i++)b[i]|=(g[s+j*P+i]??0)<<j;
   pas(b);pas(z);return [b,z];
 }
 function step(x,tip){
   const w=new Uint32Array(x.buffer);
   for(let i=0;i<w.length-1;i++)w[i]^=(w[i]>>>16)|(w[i+1]<<16);
   let i=w.length-1;w[i]=((w[i]^(w[i]>>>16))&65535)|(tip<<16);
 }
 const n=1<<(J+1), H=new Uint32Array(n), I=new Uint32Array(2*n);
 const pl=L.map(d=>Array.from({length:n},(_,j)=>Math.min(d[2*j],d[2*j+1])));
 const pr=R.map(d=>Array.from({length:2*n},(_,j)=>Math.min(d[2*j],d[2*j+1])));
 const o=new Int32Array(P),p0=new Int32Array(P);
 const best=[Infinity,-1,-1]; let used=0;
 const [b,z]=read(0);a.set(b);c.set(z);
 for(let s=0;s<P;s++){
   if(s%1009===0||s===P-1||force){const [bb,zz]=read(s);if(bb.some((v,i)=>v!==a[i]||zz[i]!==c[i]))throw Error("bad slide "+s);}
   const lim=Math.min(P,g.length-s-(J+1)*P);
   H.fill(0);I.fill(0);
   for(let i=0;i<lim;i++)I[a[i]]++;
   for(let i=lim;i<P;i++)H[a[i]&(n-1)]++;
   for(let h=0;h<Q;h++){
     let lb=0;for(let i=1;i<n;i++)lb+=pl[h][i]*H[i];
     for(let i=1;i<2*n;i++)lb+=pr[h][i]*I[i];
     if(lb>=best[0])continue;
     const l=L[h],r=R[h];
     for(let i=0;i<P;i++){
       const y=((i<lim?a[i]:a[i]&(n-1))<<1)|c[i];
       const d=i<lim?r:l;
       o[i]=d[y];p0[i]=d[y^1];
     }
     used++; const v=cost(o,p0,P-s);if(v<best[0])best.splice(0,3,v,s,h);
   }
   if(s===P-1)break;
   let tip=a[P-1];for(let j=0;j<=J;j++)tip^=(g[s+j*P]^g[s+(j+1)*P])<<j;
   step(a,tip);step(c,c[P-1]^g[s]);
 }
 return {P,J,Q,prime:prev,best,used};
}
const r=bothDeep(16384,6,16,65536,152000000);
if(r.prime!==151420231 || r.best.join()!=="45535,7542,10")throw Error(JSON.stringify(r));
```
