# Sparse gap 10: exact binary contraction cutoffs

**PROVED / FINITE-EXACT.** In actual consecutive prime blocks above 7 with ordinary gaps at most 10, if successive gaps of 10 have at least two intervening gaps, the normalized difference triangle is binary from depth **28**. Increasing the spacing gives sharper cutoffs. Each entry in the prime column below is sharp at the level of full residue admissibility, and is sharp for sufficiently late consecutive primes if Dickson's conjecture holds. The lower witnesses are not claimed to occur as actual prime words.

Let k be the minimum **index distance** between half-gaps equal to 5, so k=3 means two intervening gaps. The raw half-gap row has depth zero.

| k | Least binary depth on wheel 105 | Binary depth for primes above 7, sharp for admissible words |
|---:|---:|---:|
| 3 | 33 | 28 |
| 4–5 | 33 | 23 |
| 6–7 | 27 | 23 |
| 8 | 26 | 22 |
| 9–14 | 19 | 19 |
| ≥15 | 18 | 18 |

This extends [Cauchy's sparse ternary entry](https://github.com/eliottcassidy2000/math/commit/24ff29d18da42c552fe3e4fc21647e5a54dcbc7a) through the remaining height 2. It gives a local certificate complementary to [the cap-five depth-46 bound without spacing](https://github.com/eliottcassidy2000/math/commit/1b7e4e6d3af2ac6edd2a3c7128ba5c2df0eb4d44). It neither handles prime gaps greater than 10 nor proves that the spacing holds throughout the prime sequence.

## First gate: the pentagon for height 3

On wheel 105, two consecutive half-gaps 1,1 or 5,5 are impossible modulo 3, and the first difference cannot be 3: forming it would require adjacent raw gaps 1,4 or 2,5, which also take the same nonzero step modulo 3. A first-row 4 cannot be next to a 0, since a repeated letter adjacent to the pair 1,5 would repeat either 1 or 5. The second row is therefore bounded by 3.

If an apex after that reaches 3, maximum parentage forces the entire depth-two ancestor interval into {0,3}. This is the elementary extremal case: a 3 has parents 0 and 3, and any adjoining 0 child forces equality of its parents, propagating the extreme alphabet. The depth-one entries must be congruent modulo 3 and lie in {0,1,2,4}, with a nonconstant pair present. Only {1,4} qualifies. Thus every adjacent raw gap pair differs by 1 or 4, i.e. steps along the pentagon 1–2–3–4–5–1. The replay independently checks these short pentagon words and the necessary residue and spacing gates, recovering T=15 for k≥3 and T=14 for k≥6 as ternary caps. Nonexpansion extends each finite-cap result to all later rows.

## Second gate: height 2 needs every Pascal read even

If a depth-d apex, d≥T, is 2, then by the same maximum argument, every entry in its depth-T ancestor interval is in {0,2}. Reduction of an absolute difference modulo 2 is XOR, so every raw window of length T+1 in the cone must pass the masked parity test
```
XOR of gap parities at submasks of T = 0.
```
For T=14 the taps are the eight even positions 0,2,...,14. For T=15 they are all sixteen positions. Both masks are symmetric under reversal, so either orientation of the raw rolling buffer is equivalent. These tests are necessary but not sufficient. Maintain an actual residue x modulo 105, march by 2g for each raw half-gap g, and remember the last 5 position; once the rolling buffer is full, reject immediately if the current parity fails. Finally compute the **integer** apex at every surviving word of the target length, stopping only if an entire row is already binary.

For the stronger arithmetic column, when a word has apex 2, check the set of ordinary partial sums including zero against every additional prime q≤L+1 (L gaps). If it exhausts Z/qZ then the marked values cannot all be primes greater than q. Bigger primes cannot be exhausted by L+1 marked sites. Thus the full test covers actual starting primes greater than 29 for all certified depths. At smaller starting primes above 7, the replay checks all qualifying target windows directly from consecutive primes. At each row of the table, verify the upper endpoint for the smallest k claimed, and the lower witness at one fewer layer for the largest k claimed. For k≥15 the lower witness has a single 5. Monotonicity in k and closure of {0,1} under absolute differences give all the intermediate k and greater depths.

For example the k=3 arithmetic check keeps 11,141 wheel/spacing/parity candidates (counting root residues separately), of which 40 still have apex 2. Every one of those 40 covers all residues of some additional prime. At depth 27 the word
```
2345123451354242432312343531
```
has apex 2 and passes every offset residue test. For the strong-spacing row the 18-gap witness `121543233433234332` has one 5 and apex 2 at depth 17. Hence spacing alone cannot lower the 18 bound even with every prime modulus available. The [CRT consecutive-prime lift](https://github.com/eliottcassidy2000/math/commit/7d744089a0a1f131c1255054c97a935fe6dac8ab) explains the exact conditional meaning of admissibility: force each omitted offset composite using its own auxiliary prime, then apply [Dickson's conjecture](https://conjectures.io/problems/dickson-dickson-conjecture) to the still admissible linear forms. The marked-form device also appears in [Banks–Freiberg–Turnage-Butterbaugh](https://www.impan.pl/shop/publication/transaction/download/product/83188), whose unconditional tuple theorem does not ensure this entire prescribed word.

## Three archive draws

- [March tournament path transfer weight](https://github.com/eliottcassidy2000/math/commit/f7f8c0ed81e27a9c38b11db4be247d6fd36784a1) motivates a transfer state carrying enough local information to concatenate labelled paths. Here the last-5 clock and rolling parity window are both needed: parity alone admits unsafe paths.
- [July hereditary CRT wheel](https://github.com/eliottcassidy2000/math/commit/db0896e29869feadbda2a53338854e2753738512) motivates the split between a working small clock and full offset admissibility. The 40 candidates rejected beyond wheel 105 are a literal measured loss, not a heuristic thinning factor.
- [September Pascal circuit boundary basis](https://github.com/eliottcassidy2000/math/commit/3d2ecd1de1995a1e19121067db20ae4db1445d3a) motivates checking the exact ancestor parity support, including the missing odd taps at depth 14. The linear stencil is used only to reject impossible maxima, not to replace the integer update.

## Exact replay

The binary certificate compares surviving cases by exact integer differences. The independent pentagon check at the end verifies the only imported bounded-height input.

```js
function scan(W,L,k,T=14,stop=false,full=false){
 const unit=x=>{let a=x,b=W;while(b){const c=a%b;a=b;b=c;}return a===1;};
 const adj=Array.from({length:W},(_,x)=>unit(x)?[1,2,3,4,5].map(d=>[d,(x+2*d)%W]).filter(([d,y])=>unit(y)):[]);
 const v=new Uint8Array(L),A=new Uint8Array(L);
 const qs=Array.from({length:L+2},(_,i)=>i).filter(p=>p>7&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q));let discarded=0;
 let nodes=0,checks=0,twos=0,threes=0,witness=null,first=null;
 let m=0;for(let j=T;;j=(j-1)&T){m|=1<<j;if(j===0)break;}
 const mask=(1<<(T+1))-1;
 function pop(x){x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1;}
 function d(x,l,last,b,used){
  nodes++;
  if(l===L){checks++;A.set(v);
   for(let n=L;n>1;n--){let hi=0;for(let i=0;i<n-1;i++){A[i]=Math.abs(A[i]-A[i+1]);hi=Math.max(hi,A[i]);}if(hi<=1)return false;}
   if(full){let f=0,ofs=[0];for(const g of v){f+=g;ofs.push(f);}if(qs.some(q=>new Set(ofs.map(x=>x%q)).size===q)){discarded++;return false;}}
   if(A[0]===2)twos++;else threes++;
   if(!witness)witness={v:Array.from(v).join(''),x:first,a:A[0]};return stop;
  }
  for(const [a,y] of adj[x]){
   if(a===5 && l-last<k)continue;
   const c=((b<<1)|(a&1))&mask;if(l>=T&&pop(c&m))continue;
   v[l]=a;
   if(d(y,l+1,a===5?l:last,c,used+(a===5)))return true;
  }
  return false;
 }
 for(let x=0;x<W;x++)if(adj[x].length){first=x;if(d(x,0,-k,0,0))break;}
 return {W,L,k,T,nodes,checks,discarded,twos,threes,witness};
}
const u105=[[3,5,33,15],[6,7,27,14],[8,8,26,14],[9,14,19,14],[15,99,18,14]];
const crt=[[3,3,28,15],[4,7,23,15],[8,8,22,14],[9,14,19,14],[15,99,18,14]];
function spacing(v,k){let i0=-k;for(let i=0;i<v.length;i++)if(v[i]===5){if(i-i0<k)return false;i0=i;}return true;}
function simplex(v){while(v.length>1)v=v.slice(1).map((a,i)=>Math.abs(a-v[i]));return v[0];}
function finite(d,k){
 const bound=29+10*(d+1),p=[];
 for(let i=2;i<=bound;i++)if(!p.some(f=>i%f===0))p.push(i);
 let n=0;for(let i=0;i+d+1<p.length;i++)if(p[i]>7&&p[i]<=29){
   const v=Array.from({length:d+1},(_,j)=>(p[i+j+1]-p[i+j])/2);
   if(v.some(x=>x>5)||!spacing(v,k))continue;n++;
   if(simplex(v)>1)throw Error("small prime "+p[i]);
 }return n;
}
function check(bank,full){
 for(const [k,l,d,t] of bank){
  const r=scan(105,d+1,k,t,false,full);
  const a=scan(105,d,l,l>=6?14:15,true,full);
  if(r.witness||!a.witness||a.witness.a!==2)throw Error([k,l,d,t,r,a]);
  const v=Array.from(a.witness.v,Number);
  if(!spacing(v,l)||simplex(v)!==2)throw Error('lower');
  console.log({k,l,d,t,nodes:r.nodes,checks:r.checks,discarded:r.discarded,witness:a.witness,small:full?finite(d,k):null});
 }
}
check(u105,false);check(crt,true);

function pentagonCheck(k,T){
 let paths=0;const a=new Uint8Array(T+1);
 function step(x,l,last){
  if(l===a.length){paths++;if(simplex(Array.from(a))===3)throw Error("ternary gate");return;}
  for(let y=1;y<=5;y++){
   if(y===5&&l-last<k)continue;
   if(l&&![1,4].includes(Math.abs(a[l-1]-y)))continue;
   const z=(x+2*y)%105;if(!(z%3&&z%5&&z%7))continue;
   a[l]=y;step(z,l+1,y===5?l:last);
  }
 }
 for(let x=0;x<105;x++)if(x%3&&x%5&&x%7)step(x,0,-k);
 return paths;
}
const ternaryPaths=[pentagonCheck(3,15),pentagonCheck(6,14)];
console.log({ternaryPaths});

```
