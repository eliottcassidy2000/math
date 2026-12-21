# All eight three-block lifts share one small-wheel phase

The [three-block carrier at slope 5](https://github.com/eliottcassidy2000/math/blob/7a6bb6b47c2e3cf87b66a64d9eae52712811fc89/research/weil-gilbreath-tiled-meeting-fibres-exact-active-prime-cutoff.md) has eight choices of the middle bits of 0?1|0?1|0?1. Among starts in its six common phases modulo 2310, searching through endpoint 3,500,000,000 gives **five of the eight choices somewhere**, and **four choices at the same phase 1681**. The first start in each surviving cell is listed below; a dash means no hit in this specific range.

| Mask (low bit is the first block) | 547 | 757 | 1009 | 1219 | 1471 | 1681 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | – | – | – | – | – | – |
| 1 | – | 5909737 | – | – | – | – |
| 2 | – | – | – | – | – | 3013311211 |
| 3 | – | – | – | 1889770639 | – | 45210691 |
| 4 | 1006158007 | – | – | – | – | 1433225011 |
| 5 | – | – | – | – | – | – |
| 6 | – | – | – | – | – | – |
| 7 | – | – | – | 1257193309 | – | 2810620261 |

## Method and independent interval checks

For each mask the retained offsets are 10i+2b_i for i=0,…,8. First restrict to a starting residue that protects the union of all eight candidate tapes at the primes up to 11. CRT extends each such residue through 23 for the nine *selected* offsets only, preserving the distinction between a phase shared modulo 2310 and a shared extended wheel. Further divisibility tests, followed by a Fermat necessary test, reduce the number of candidates. Every purported witness is checked by exact trial division at *every* integer position, independently in the verifier below, and absolute differences produce the literal row.

This first range improves the local comparison from multiple phases to four choices sharing one phase. The targeted continuation below closes the finite fibre.

```js

function hunt(hi){
 const phases=[547,757,1009,1219,1471,1681],P=[];
 for(let p=2;p*p<=hi;p++){let ok=true;for(const q of P){if(q*q>p)break;if(p%q===0){ok=false;break;}}if(ok)P.push(p);}
 function trial(x){for(const q of P){if(q*q>x)break;if(x%q===0)return false;}return x>1;}
 function fermat(x){const y=BigInt(x);let k=y-1n,a=2n,s=1n;for(;k;k>>=1n,a=a*a%y)if(k&1n)s=s*a%y;return s===1n;}
 const mod=(a,p)=>(a%p+p)%p, out=[];
 for(let mask=0;mask<8;mask++){
  const D=Array.from({length:9},(_,i)=>10*i+2*(i%3===2?1:i%3===1?(mask>>(i/3|0)&1):0));
  const D0=new Set(D), holes=Array.from({length:42},(_,i)=>2*i).filter(o=>!D0.has(o));
  const Q=P.filter(p=>p>=13&&p<=211);
  const A=Q.map(p=>{const f=new Uint8Array(p);f.fill(1);for(const o of D)f[mod(-o,p)]=0;return f;});
  let M=2310,R=phases.slice(),cut=Q.findIndex(p=>p===23);
  for(let j=0;j<=cut;j++){const p=Q[j],n=[];for(const x of R)for(let z=x;z<x+M*p;z+=M)if(A[j][z%p])n.push(z);R=n;M*=p;}
  const tests=Q.slice(cut+1).map((p,j)=>[p,A[cut+1+j]]);let first=Array(phases.length).fill(0);
  for(const r of R){
   const phase=phases.indexOf(r%2310);if(phase<0)throw Error();
   for(let x=r;x+82<=hi&&(!first[phase]||x<first[phase]);x+=M){
    let i=0;for(;i<tests.length;i++){const [p,f]=tests[i];if(!f[x%p])break;}if(i<tests.length)continue;
    if(D.every(o=>fermat(x+o))&&D.every(o=>trial(x+o))&&holes.every(o=>!trial(x+o)))first[phase]=x;
   }
  }
  out.push([mask,first]);
 }
 return out;
}

const expected=[[0,[0,0,0,0,0,0]],[1,[0,5909737,0,0,0,0]],[2,[0,0,0,0,0,3013311211]],[3,[0,0,0,1889770639,0,45210691]],[4,[1006158007,0,0,0,0,1433225011]],[5,[0,0,0,0,0,0]],[6,[0,0,0,0,0,0]],[7,[0,0,0,1257193309,0,2810620261]]];
const got=hunt(3500000000);
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error("census");
function checkPrime(n){
 if(n<2)return false;if(n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
const rows=new Set();
for(const [mask,ff] of got)for(let phase=0;phase<ff.length;phase++){
 const p=ff[phase];if(!p)continue;
 const off=Array.from({length:83},(_,i)=>i).filter(i=>checkPrime(p+i));
 const want=Array.from({length:9},(_,i)=>10*i+2*(i%3===2?1:i%3===1?(mask>>(i/3|0)&1):0));
 if(want.join()!==off.join()||p%2310!==[547,757,1009,1219,1471,1681][phase])throw Error("full interval");
 let a=off.map(x=>x/2);for(let j=0;j<3;j++)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 if(a.some(x=>x>1))throw Error("literal row");
 if(phase===5)rows.add(a.join(""));
}
if(rows.size!==4)throw Error("same-phase outputs");
```

## Full eight-lift fibre in phase 1681

The targeted continuation in phase 1681 mod 2310 finishes all eight masks at the same slope 5. The last block starts at **42,900,367,651** and ends 82 later. These starts are minimal for their mask in that phase: the initial census above and the two consecutive targeted sweeps use exact CRT enumeration over every candidate in the searched interval. The witnesses themselves are checked by trial division of all **664** integer positions, independent of that enumeration.

| Mask | Start | Literal third row |
| ---: | ---: | --- |
| 0 | 20038609501 | `110110` |
| 1 | 19128714361 | `000110` |
| 2 | 3013311211 | `101000` |
| 3 | 45210691 | `011000` |
| 4 | 1433225011 | `110101` |
| 5 | 28708513051 | `000101` |
| 6 | 42900367651 | `101011` |
| 7 | 2810620261 | `011011` |

To reproduce the targeted continuation, set phases to [1681], and replace the initial x=r in hunt by x=r+M*Math.ceil((lowerEndpoint-82-r)/M). Sweep masks [0,1,5,6] with lowerEndpoint 3500000000 and hi 40000000000, then mask 6 with lowerEndpoint 40000000000 and hi 42900367733. The early bound for high values is first[phase]. For a witness-only replay, replace the matrix test by the eight starts in the table and run the independent checkPrime loop on them.

This closes the named finite fibre unconditionally. The windows share the candidate board, slope, unit, and phase; they are not co-located and do not constrain the leading column.
