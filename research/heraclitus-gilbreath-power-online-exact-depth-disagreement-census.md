# Every exact-recovery depth in the prime-power online fixture

[Neményi's all-prime-power online certificate](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md) and [Erdős's four-state replay](https://github.com/eliottcassidy2000/math/blob/a30af673b77ad46a180bc01f761348b9a10c4de1/research/erdos-gilbreath-all-prime-powers-four-state-online-replay.md) certify binary row 174 from arrived bands. [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/9f6a27e0138accce35f2831333822161356b3bd0/abstract-concepts/gilbreath-row51-one-band-exact-online-lag.md) gives one-band exact recovery at row 51. Here is the complete **zero-delay disagreement census by depth** from 51 to 174, with no final endpoint supplied and prime-power bases allowed to vary. It independently confirms [Neményi's simultaneous sharp-depth result](https://github.com/eliottcassidy2000/math/blob/c3903d4a4b3ddc3b10e85312bc4af44bcfb9aeb2/research/nemenyi-row129-all-prime-powers-exact-zero-delay.md).

At each depth d count a prefix stop once if the rightmost row-d cell is not uniquely determined by the arrived bands. This counts **stops**, not pairs, live states, or entire differing rows. Selected values:
```
depth     51  60  70  80  90  100  110  120  123–128  129–174
stops    595 300 158  78  37   15    7    2       1        0
```
The nonzero counts, in order from depth 51 through 128, are:
```
[595,553,503,471,437,409,383,355,325,300,276,256,245,232,220,209,193,177,168,158,145,136,125,119,107,100,92,86,80,78,69,64,58,52,50,49,45,42,40,37,33,30,27,24,21,20,20,17,15,15,14,14,13,12,10,10,8,8,7,7,6,4,4,3,3,3,3,3,3,2,2,2,1,1,1,1,1,1]
```
A certain rightmost cell agrees with the actual tape (the actual tape remains a candidate). If every stop is certain at a depth, every cell of every prefix is therefore certain, since each cell ends at one of these stops. Thus the census proves **sharp uniform exact recovery at row 129**. This is not the binary depth.

The unique row-128 obstructing stop has rank 4,692,521. The actual final gap there is 76 half-steps from 80,420,117 to 80,420,269. Keep the entire earlier true tape and take the other coarse-band value, 78, to reach 80,420,273. Both endings are genuine primes. Trial division on the last 130 primes of the actual collar followed by literal absolute differences gives rightmost row-128 values 0 and 2. That one-gap counterexample proves that the zero-delay exact-depth lower bound holds even in the prime-only sublanguage. This does not require treating the two distinct endings as consecutive to the same starting point.

## Reproduction

The direct finite verification is independent of closed swap lists, the next forced singleton, and supplied endpoints. Use Erdős's four-state recurrence, compare actual integer entries at every retained depth on every arrival, and merge only equal position/diagonal states. In the code the actual gaps only generate their two-value bands. No test discards an open history based on a future band. The four-state peak and exact transition count check the entire stream.

```js
function verify(all){const N=8388608,E=148948157,M=E+4*N+8,D=174,S=new Uint8Array((M>>1)+1); S[0]=1;for(let p=3;p*p<=M;p+=2)if(!S[p>>1])for(let x=p*p;x<=M;x+=2*p)S[x>>1]=1;
const lo=new Uint8Array(N),hi=new Uint8Array(N);let j=0,prev=3,actual=3;for(let x=5;x<=M;x+=2)if(!S[x>>1]){const g=(x-prev)/2,b=g<3?g:3+4*((g-3)>>2)+((g-3)&1);lo[j]=b;hi[j]=g<3?b:b+2;prev=x;if(++j===N){actual=x;break;}}if(actual!==E)throw Error(actual);
const pow=new Set();for(let p=3;p*p<=M;p+=2)if(!S[p>>1]&&(all||[3,5,7,11,13,61,809,5897].includes(p)))for(let z=p*p;z<=M;z*=p)pow.add(z);const ok=z=>!S[z>>1]||pow.has(z);
const pool=()=>Array.from({length:32},()=>({p:0,a:new Uint8Array(D+1)}));const mismatch=new Uint32Array(175),witness=Array(175).fill(null);let A=pool(),B=pool(),n=1,peak=0,seen=0,powerTransitions=0,coalescences=0,cuts=[];A[0].p=3;
for(let j=0;j<N;j++){let m=0;const cap=Math.min(D,j);
 for(let i=0;i<n;i++){const s=A[i],v=s.p,old=s.a;for(let g=lo[j];g<=hi[j];g+=2){const p=v+2*g;if(!ok(p))continue;if(m===B.length)throw Error("pool");
 const a=B[m].a;a[0]=g;for(let r=1;r<=cap;r++){const t=old[r-1]-a[r-1];a[r]=t<0?-t:t;}
 
 seen++;if(S[p>>1])powerTransitions++;
 let same=false;for(let k=0;k<m;k++)if(B[k].p===p){const t=B[k].a;let r=0;while(r<=cap&&t[r]===a[r])r++;if(r>cap){same=true;coalescences++;break;}}
 if(!same)B[m++].p=p;
 }}if(!m)throw Error("empty");n=m;peak=Math.max(peak,n);[A,B]=[B,A];
 if(n>1)for(let d=51;d<=cap;d++){const v=A[0].a[d];for(let i=1;i<n;i++)if(A[i].a[d]!==v){mismatch[d]++;if(!witness[d])witness[d]=[j+1,A[0].p,A[i].p,v,A[i].a[d]];break;}}
}
return {mismatch:[...mismatch],witness,end:A.slice(0,n).map(s=>s.p),seen,peak,powerTransitions,coalescences,powers:pow.size};}

const out=verify(true);
if(out.seen!==8716875 || out.peak!==4 || out.end.join()!=="148948157" ||
 out.mismatch.slice(51,129).join()!=="595,553,503,471,437,409,383,355,325,300,276,256,245,232,220,209,193,177,168,158,145,136,125,119,107,100,92,86,80,78,69,64,58,52,50,49,45,42,40,37,33,30,27,24,21,20,20,17,15,15,14,14,13,12,10,10,8,8,7,7,6,4,4,3,3,3,3,3,3,2,2,2,1,1,1,1,1,1" ||
 out.mismatch.slice(129).some(Boolean) ||
 out.witness[128].join()!=="4692521,80420269,80420273,0,2") throw Error("census");
```

This remains finite exact reconstruction from coarse data, not an assertion about the original conjecture for unbounded primes.
