# Positive multiples of three in deeper capped Gilbreath rows

The [linear-rail cutoffs](https://github.com/eliottcassidy2000/math/blob/ef6635564cb07af403983e4c193bf6d2eefee04e/research/littlewood-gilbreath-divisible-rail-sharp-wheel-cutoffs.md) constrain runs with an underlying constant residue. This test allows every raw half-gap from 1 to H. Keep a run only if **every depth-d entry is a positive multiple of 3**. In particular, zero wedges are not counted. This complements the [deeper even-run census](https://github.com/eliottcassidy2000/math/blob/cbdd9a173f9125dd2e8404da33e6a359dd41e2c1/research/erdos-gilbreath-deep-even-runs-sharp-small-cap-wheel.md): its parity constraint need not impose positive height.

## Sharp upper bounds from prime admissibility

The maximum number of cells in the run, for actual primes starting above 31, is at most the corresponding entry. Each value is attained by an all-prime-admissible offset pattern; that does **not** assert attainment by actual consecutive primes.

| Half-gap cap H | depth 2 | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2 | 8 | 4 | 12 | 6 | 8 |
| 6 | 3 | 10 | 5 | 12 | 6 | 8 |
| 7 | 8 | 14 | 8 | 12 | 17 | 13 |
| 8 | 14 | 27 | 34 | 26 | 28 | 25 |
| 9 | 16 | 28 | 35 | 28 | 28 | 28 |

All upper searches exhaust their trees, with the wheel through 31. The depth-two bounds agree with [Parmenides' independent positive-run test](https://github.com/eliottcassidy2000/abstract-structures/blob/26d5cb9c8d00ae99f14fefa086e079f09f9086c6/abstract-concepts/gilbreath-positive-depth-two-mod-three-wheel.md) at caps 5, 6 and 9; the larger actual census finds an eight-cell example at cap 9. At H=9, depth 4, only two words reach 35 cells; they are reversals, have 40 prime sites over span 396, and every output cell is 3. One is one of the two (mutually reversed) 34-cell patterns at cap 8 with a terminal 9 appended. No run of 36 qualifies at cap 9, regardless of the initial residue or the size of the starting prime above 31.

Append each raw half-gap g to the word's right edge, using the overlapping previous right edge to compute all new entries. Once the edge has a depth-d value, reject it if the value is 0 or nonzero mod 3. Maintain a separate mask of possible initial prime residues at each test prime, deleting the one residue that would make the newly appended site divisible. Neither rejection can be repaired by a later append. This proves the upper half because every actual valid word traverses the exact prefix tree. For the lower half in the admissibility model, explicitly test each maximal word at all odd primes up to its number of sites; larger primes cannot have all residues covered. Here every maximal word passes that final check.

There is an additional Rule-90 diagnostic. If the entire depth-d run is exactly 3 (automatic for H≤6), then the d-th binary forward difference of its raw half-gaps is the constant 1. For the prime-color tape a_i=(p_i−1)/2 mod 2, the (d+1)-st forward difference is 1. Let Q be the least power of two at least d+1. On every Q-step window within this tape, its endpoint colors **flip** if Q=d+1 and **agree** otherwise, because the Q-th binary forward difference is the XOR of its two endpoints. The diagnostic remains necessary, not sufficient for an integer height 3.

## Actual primes

A separate scan of all 11,078,936 odd primes through 200 million, with starts above 31, gives the following exact maxima:

| Half-gap cap H | depth 2 | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2 | 5 | 4 | 5 | 3 | 3 |
| 6 | 3 | 6 | 5 | 5 | 3 | 3 |
| 7 | 6 | 6 | 5 | 5 | 4 | 4 |
| 8 | 8 | 7 | 6 | 7 | 5 | 5 |
| 9 | 8 | 7 | 6 | 7 | 6 | 5 |

All 30 displayed maxima have their first witnesses independently checked by trial division for every integer site and by direct folding. For example, at cap 5 the depth-four ceiling is **attained** between 1,069,543 and 1,069,591. At cap 9, depth 4, the observed maximum is only **six**, first seen at 10,703,411–10,703,513.

A targeted CRT search additionally excludes all ten maximum-length oriented words for (H,d)=(5,3),(5,5),(8,3),(8,4),(9,3),(9,4) with starts above 127 and terminal prime at most 10^10. Their numbers of starts passing all tests through 127 are, respectively by case, 2813, 2, 0, 0, 0, 0 (summing orientations). None of the 2815 surviving starts has all marked sites prime. This does not exclude shorter runs above the census limit.

## Replays

Prefix masks (cutoff flags must be false for a claimed exhaustive row). Passing the last wheel test and the separate all-prime-admissibility test are both necessary for the stated sharpness.

```js
const P=[3,5,7,11,13,17,19,23,29,31], R=P.map(p=>2**p-2), OUT=[];
function run(H,d,maxNode=1e7){
 const a=[], counts=[], terminals=[], all=[];let n=0,deep=0,stopped=false;
 function rec(offset,M){
  const len=a.length;
  if(len>d){const l=len-d;counts[l]=(counts[l]||0)+1;if(l>deep){deep=l;terminals.length=0;}if(l===deep)terminals.push(a.slice());}
  if(++n>=maxNode||len>=100){stopped=true;return;}
  for(let x=1;x<=H;x++){
   let j=len,i=0;const row=[x];while(i<d&&i<len){row.push(Math.abs(row[i]-a[len-1][i]));i++;}
   if(len>=d&&(!row[d]||row[d]%3))continue;
   const t=offset+2*x,K=M.map((m,k)=>m&~(1<<((P[k]-t%P[k])%P[k])));
   if(!K.every(Boolean))continue;
   a.push(row);rec(t,K);a.pop();if(stopped)return;
  }
 }
 rec(0,R);return {H,d,n,deep,counts,stopped,terms:terminals.map(w=>w.map(r=>r[0]))};
}
for(const H of [5,6,7,8,9])for(const d of [2,3,4,5,6,7]){const r=run(H,d);OUT.push(r);console.log(JSON.stringify({H,d,n:r.n,max:r.deep,terms:r.terms.length,one:r.terms[0],stopped:r.stopped}));}
for(const r of OUT)for(const w of r.terms){const S=[0];for(const g of w)S.push(S.at(-1)+2*g);for(let p=3;p<=S.length;p+=2){let prime=true;for(let j=2;j*j<=p;j++)if(p%j===0)prime=false;if(prime&&new Set(S.map(x=>x%p)).size===p)throw Error("admissibility");}}
```

Actual-prime scan (arrays indexed by H=5,…,9 and d=2,…,7). At the right edge, the candidate count is the smaller of the positive-divisible streak and the number of recent gaps allowed by H after paying d initial gaps.

```js
const X=200000000, MAX=7, LO=31, PR=[], f=new Uint8Array(Math.floor(Math.sqrt(X))+1);
for(let p=3;p<f.length;p+=2)if(!f[p]){PR.push(p);for(let i=p*p;i<f.length;i+=2*p)f[i]=1;}
const N=1<<19, mask=new Uint8Array(N), ring=new Uint32Array(128), E=new Uint16Array(MAX+1), streak=new Uint32Array(MAX+1), bad=new Int32Array(10).fill(-1);
const B=Array.from({length:10},()=>Array.from({length:MAX+1},()=>[0,0,0]));
let prev=0,gix=-1,pr=0;
for(let lo=3;lo<=X;lo+=2*N){let m=Math.min(N,1+Math.floor((X-lo)/2));mask.fill(0);
for(const p of PR){if(p*p>lo+2*(m-1))break;let x=Math.max(p*p,Math.ceil(lo/p)*p);if(!(x&1))x+=p;for(let i=(x-lo)>>1;i<m;i+=p)mask[i]=1;}
for(let i=0;i<m;i++)if(!mask[i]){const p=lo+2*i;pr++;if(prev<=LO){prev=p;continue;}
 const g=(p-prev)/2;prev=p;gix++;ring[gix&127]=p;
 for(let h=5;h<=9;h++)if(g>h)bad[h]=gix;
 let a=g;for(let d=0;d<=MAX;d++){const old=E[d];E[d]=a;if(d>=2&&gix>=d){
  if(a>0&&a%3===0){streak[d]++;for(let h=5;h<=9;h++){const n=Math.min(streak[d],gix-bad[h]-d);
   if(n>B[h][d][0])B[h][d]=[n,n+d>gix?37:ring[(gix-n-d)&127],p];
  }}else streak[d]=0;
 }a=Math.abs(a-old);}
}}
console.log(JSON.stringify({X,pr,B:B.slice(5).map(b=>b.slice(2))}));
```

Targeted CRT check (run in the same scope as the prefix replay). Sorting primes changes enumeration cost only. The residue list at each step contains all least nonnegative prefix CRT representatives not exceeding the maximum possible start. Rejected representatives cannot reappear when a larger modulus is added.

```js
const X=10000000000, LO=127, sieve=new Uint8Array(Math.ceil(Math.sqrt(X))+1), PR=[];
for(let p=2;p<sieve.length;p++)if(!sieve[p]){PR.push(p);for(let t=p*p;t<sieve.length;t+=p)sieve[t]=1;}
function prime(x){for(const p of PR){if(p*p>x)return true;if(x%p===0)return x===p;}return true;}
const small=PR.filter(p=>p>2&&p<=127);
function check(w){
 const A=[0];for(const h of w)A.push(A.at(-1)+2*h);const U=Math.floor((X-A.at(-1)-1)/2);
 const data=small.map(p=>{const bad=new Set(A.map(a=>(p-((p+1)/2*(a+1))%p)%p));const R=Array.from({length:p},(_,i)=>i).filter(i=>!bad.has(i));return {p,bad,R};}).sort((a,b)=>(a.R.length/a.p-b.R.length/b.p)||a.p-b.p);
 let M=1,L=[0],done=0,stages=[];
 while(M<=U&&done<data.length&&L.length){
  const {p,R}=data[done++], m=M%p;let inv=1;while(inv*m%p!==1)inv++;
  let K=[];for(const a of L)for(const b of R){const t=(((b-a%p+p)%p)*inv)%p,x=a+M*t;if(x<=U)K.push(x);}
  L=K;M*=p;stages.push([p,L.length]);
 }
 const hits=[],tups=[];let phase=0;
 for(const a of L)for(let u=a;u<=U;u+=M){const x=2*u+1;if(x<=LO||data.slice(done).some(({p,bad})=>bad.has(u%p)))continue;phase++;if(!A.every(a=>prime(x+a)))continue;tups.push(x);const S=new Set(A);let yes=true;for(let t=2;t<A.at(-1);t+=2)if(!S.has(t)&&prime(x+t)){yes=false;break;}if(yes)hits.push(x);}
 return {w,phase,tups,hits,stages};
}
const relevant=OUT.filter(r=>(r.H===5&&[3,5].includes(r.d))||([8,9].includes(r.H)&&[3,4].includes(r.d)));
const words=[...new Set(relevant.flatMap(r=>r.terms.map(w=>w.join(","))))].map(s=>s.split(",").map(Number));
const rep=words.map(check);
if(rep.length!==10||rep.reduce((a,x)=>a+x.phase,0)!==2815||rep.some(x=>x.tups.length))throw Error("targeted replay");
```
