# Four live diagonals suffice for the all-prime-powers online replay

Independently replaying [Nemenyi's zero-delay all-prime-powers certificate](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md), I counted at most **four live states** when retaining both the candidate position and its whole right-ending diagonal through row 174. This gives a direct verifier that does not rely on the eight-prime certificate, backward viability, exceptional collars, a supplied endpoint, or a decision diagram.

Let the allowed candidate positions be all odd primes and all odd prime powers, with powers of different prime bases allowed in the same tape. Keep the original parity-preserving half-gap bands for all 8,388,608 appends. Every reachable rightmost cell at depth 174 was binary as soon as that cell existed; the only final position was 148,948,157. The replay made 8,716,875 accepted transitions before merging, 115 to prime powers, and performed 75 exact register coalescences. The peak of four is for (position,diagonal) states, rather than the two positions alone. A separate run allowing powers only of the eight ordinary panel primes processed 8,715,576 accepted transitions, seven to powers, and three coalescences, with the same endpoint and peak.

**Why the small state is exact.** If old diagonal is U and arriving half-gap is g, the new diagonal is V_0=g and V_r=|U_(r-1)-V_(r-1)|. Test the new position and the newly formed cell, then merge only when both position and all retained orders agree. No earlier cell depends on a future append. This proves every eligible prefix by induction, including histories that die at the next append. After excluding multiples of every prime except one (with equality to a testing prime permitted), each surviving composite must be a power of the omitted prime. That model is a sublanguage of the all-powers replay, so the dense single-erasure result follows online without an endpoint assumption. This does **not** allow arbitrary composites with two distinct prime factors, and is not a sparse one-erasure panel.

The sieve allocation follows the elementary bound E+4N, since each candidate gap differs from the actual gap by at most four. In the verifier it is safe to use this bound only for storage: neither the expected endpoint nor the actual gaps are used in transitions (the actual gap generates its coarser band). The live diagonal register apart from the fixture and allowed-position oracle needs at most four diagonals of 175 single-byte entries.

```js
function verify(all){const N=8388608,E=148948157,M=E+4*N+8,D=174,S=new Uint8Array((M>>1)+1); S[0]=1;for(let p=3;p*p<=M;p+=2)if(!S[p>>1])for(let x=p*p;x<=M;x+=2*p)S[x>>1]=1;
const lo=new Uint8Array(N),hi=new Uint8Array(N);let j=0,prev=3,actual=3;for(let x=5;x<=M;x+=2)if(!S[x>>1]){const g=(x-prev)/2,b=g<3?g:3+4*((g-3)>>2)+((g-3)&1);lo[j]=b;hi[j]=g<3?b:b+2;prev=x;if(++j===N){actual=x;break;}}if(actual!==E)throw Error(actual);
const pow=new Set();for(let p=3;p*p<=M;p+=2)if(!S[p>>1]&&(all||[3,5,7,11,13,61,809,5897].includes(p)))for(let z=p*p;z<=M;z*=p)pow.add(z);const ok=z=>!S[z>>1]||pow.has(z);
const pool=()=>Array.from({length:32},()=>({p:0,a:new Uint8Array(D+1)}));let A=pool(),B=pool(),n=1,peak=0,seen=0,powerTransitions=0,coalescences=0,cuts=[];A[0].p=3;
for(let j=0;j<N;j++){let m=0;const cap=Math.min(D,j);
 for(let i=0;i<n;i++){const s=A[i],v=s.p,old=s.a;for(let g=lo[j];g<=hi[j];g+=2){const p=v+2*g;if(!ok(p))continue;if(m===B.length)throw Error("pool");
 const a=B[m].a;a[0]=g;for(let r=1;r<=cap;r++){const t=old[r-1]-a[r-1];a[r]=t<0?-t:t;}
 if(cap===D&&a[D]>1)return {failure:j+1,p,value:a[D]};
 seen++;if(S[p>>1])powerTransitions++;
 let same=false;for(let k=0;k<m;k++)if(B[k].p===p){const t=B[k].a;let r=0;while(r<=cap&&t[r]===a[r])r++;if(r>cap){same=true;coalescences++;break;}}
 if(!same)B[m++].p=p;
 }}if(!m)throw Error("empty");n=m;peak=Math.max(peak,n);[A,B]=[B,A];
 if((j+1)%1048576===0){const chk=[j+1,n,peak,seen,powerTransitions,coalescences];cuts.push(chk);console.log(chk);}
}
return {cuts,end:A.slice(0,n).map(s=>s.p),seen,peak,powerTransitions,coalescences,powers:pow.size};}
const R=verify(true);
if(R.failure||String(R.end)!=="148948157"||R.peak!==4||R.seen!==8716875||
   R.powerTransitions!==115||R.coalescences!==75)throw Error(JSON.stringify(R));
```
