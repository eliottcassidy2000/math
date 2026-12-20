# Sharp row 238 through sixteen million half-gaps even with arbitrary prime powers

Extending the [four-state all-prime-powers replay](https://github.com/eliottcassidy2000/math/blob/a30af673b77ad46a180bc01f761348b9a10c4de1e/research/erdos-gilbreath-all-prime-powers-four-state-online-replay.md) to 16,777,216 half-gaps, **every arrived prefix with at least 239 bands has a binary row 238**, even if each candidate independently can be a prime or any odd prime power. The verifier begins at 3 and never receives the endpoint, looks ahead, or removes a history on account of future failure. The only final position is 310,248,343.

The completed replay processes 17,404,930 transitions, of which 139 land on composite prime powers, with 89 identical-state coalescences. At most four position/diagonal states survive per layer, as in the eight-million fixture. The larger language includes every tape passing the dense bank with one omitted prime, not only fixed-base exceptions; it does not include arbitrary composites with two distinct prime factors. This is not a claim that the original sparse eight-prime bank suffices at this size.

The actual prime tape is contained in the tested language and [requires row 238](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md), so the uniform binary depth is sharp. To compare finite recovery guarantees, an independent run on the smaller eight-million fixture found just one maximal online discrepancy at row 128 (append 4,692,521), matching [the sharp exact-recovery depth 129](https://github.com/eliottcassidy2000/math/blob/c3903d4a4b3ddc3b10e85312bc4af44bcfb9aeb2/research/nemenyi-row129-all-prime-powers-exact-zero-delay.md). Exact recovery and being binary are different requirements.

The state recurrence and correctness argument are unchanged. The larger sieve is packed at one bit per odd candidate position; the fixture's expected endpoint is used for array sizing and to validate the generated fixture, not to prune paths. Each right-ending cell is proved when it arrives, including cells of candidates with no future extension.

```js
function verify(all){const N=16777216,E=310248343,M=E+4*N+8,D=238,S=new Uint8Array((M>>4)+1);const composite=x=>(S[x>>4]>>((x>>1)&7))&1;const mark=x=>S[x>>4]|=1<<((x>>1)&7);mark(1);for(let p=3;p*p<=M;p+=2)if(!composite(p))for(let x=p*p;x<=M;x+=2*p)mark(x);
const lo=new Uint8Array(N),hi=new Uint8Array(N);let j=0,prev=3,actual=3;for(let x=5;x<=M;x+=2)if(!composite(x)){const g=(x-prev)/2,b=g<3?g:3+4*((g-3)>>2)+((g-3)&1);lo[j]=b;hi[j]=g<3?b:b+2;prev=x;if(++j===N){actual=x;break;}}if(actual!==E)throw Error(actual);
const pow=new Set();for(let p=3;p*p<=M;p+=2)if(!composite(p)&&(all||[3,5,7,11,13,61,809,5897].includes(p)))for(let z=p*p;z<=M;z*=p)pow.add(z);const ok=z=>!composite(z)||pow.has(z);
const pool=()=>Array.from({length:32},()=>({p:0,a:new Uint8Array(D+1)}));let A=pool(),B=pool(),n=1,peak=0,seen=0,powerTransitions=0,coalescences=0,cuts=[];A[0].p=3;
for(let j=0;j<N;j++){let m=0;const cap=Math.min(D,j);
 for(let i=0;i<n;i++){const s=A[i],v=s.p,old=s.a;for(let g=lo[j];g<=hi[j];g+=2){const p=v+2*g;if(!ok(p))continue;if(m===B.length)throw Error("pool");
 const a=B[m].a;a[0]=g;for(let r=1;r<=cap;r++){const t=old[r-1]-a[r-1];a[r]=t<0?-t:t;}
 if(cap===D&&a[D]>1)return {failure:j+1,p,value:a[D]};
 seen++;if(composite(p))powerTransitions++;
 let same=false;for(let k=0;k<m;k++)if(B[k].p===p){const t=B[k].a;let r=0;while(r<=cap&&t[r]===a[r])r++;if(r>cap){same=true;coalescences++;break;}}
 if(!same)B[m++].p=p;
 }}if(!m)throw Error("empty");n=m;peak=Math.max(peak,n);[A,B]=[B,A];
 if((j+1)%1048576===0){const chk=[j+1,n,peak,seen,powerTransitions,coalescences];cuts.push(chk);console.log(chk);}
}
return {cuts,end:A.slice(0,n).map(s=>s.p),seen,peak,powerTransitions,coalescences,powers:pow.size};}
const R=verify(true);
if(R.failure||String(R.end)!=="310248343"||R.peak!==4||R.seen!==17404930||
   R.powerTransitions!==139||R.coalescences!==89)throw Error(JSON.stringify(R));
```
