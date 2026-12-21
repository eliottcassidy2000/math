# Literal depth-32 prime words: full coverage through width sixteen

Extend [Littlewood's complete twelve-bit census](https://github.com/eliottcassidy2000/math/blob/06a947060f805125e0eed866cedb9e91a7e95e9d/research/littlewood-gilbreath-exact-binary-full-shift-and-4096-prime-words.md). Use successive absolute differences of the *half-gaps*, not residues, on actual consecutive odd prime windows with first prime 59 mod 60. At depth 32, all 16,384 binary words of width 14 occur; the last first occurrence ends at **63,226,753**. The last first occurrence at width 13 ends at **27,515,051**. As a codec check the width-12 endpoint reproduces Littlewood's 9,669,389 exactly.

| Width | Binary words through 100,000,000 | Full count | Last first endpoint when complete |
|---:|---:|---:|---:|
| 12 | 4096 | 4096 | 9669389 |
| 13 | 8192 | 8192 | 27515051 |
| 14 | 16384 | 16384 | 63226753 |
| 15 | 32760 | 32768 | — |
| 16 | 64424 | 65536 | — |

I independently audited all 16384 width-14 witness windows: trial division checked 5,387,661 odd positions, including omissions, then the literal integer rows were rebuilt from scratch and checked against the named bit masks.

## Segmented exact audit

The sieve starts from the odd primes. Keep the last depth + maxWidth − 1 primes between segments; at the next segment report only windows whose endpoint is new. The first stored row is depth one, so exactly 31 further absolute-difference passes yield depth 32. At each index the independent rolling binary word only indexes a count if *every* live integer height is at most one. All entries remain nonnegative. The following two functions regenerate the frontier and the independent trial audit.

```js
const scan=undefined;
const audit=(T,E,L,phase=59,d=32,step=1)=>{
const cap=Math.floor(Math.sqrt(E.reduce((a,b)=>Math.max(a,b),0))),primeList=[];
for(let j=2;j<=cap;j++){let b=true;for(const p of primeList){if(p*p>j)break;if(j%p===0){b=false;break;}}if(b)primeList.push(j);}
function prime(x){for(const p of primeList){if(p*p>x)break;if(x%p===0)return false;}return true;}
let cells=0,checked=0;
for(let mask=0;mask<T.length;mask+=step){const from=T[mask],to=E[mask];if(from%60!==phase||!to)throw Error([mask,from,to]);let A=[];for(let p=from;p<=to;p+=2){if(prime(p))A.push((p-1)/2);cells++;}if(A.length!==d+L)throw Error([mask,from,to,A.length]);for(let j=0;j<d;j++)A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));if(A.some((x,i)=>x!==(mask>>i&1)))throw Error([mask,A]);checked++;}
return {checked,cells};
};
const r=scan(100000000,[12,13,14,15,16]);
if(JSON.stringify([r.counts,r.first,r.oldnum])!=="[[4096,8192,16384,32760,64424],[9669389,27515051,63226753,0,0],5761454]")throw Error("scan");
const a=audit(r.tables[2],r.ends[2],14);
if(JSON.stringify(a)!=="{\"checked\":16384,\"cells\":5387661}")throw Error("direct audit");
```

These words occur in independently located bulk windows. There is no claim about one simultaneous shift, arbitrary width, or the leading wall.

## Extended fixed-depth, fixed-phase census

Extending the same sieve to 450,000,000 gives full coverage at widths **15 and 16** as well, still keeping depth 32 and starting phase 59 mod 60 fixed. This differs from [varying the depth or dropping the phase constraint](https://github.com/eliottcassidy2000/math/blob/f843ce31d4052913ebf5ffd64513fae33702646d/research/riemann-gilbreath-all-18-bit-literal-prime-words.md).

| Width | Found through 450,000,000 | Last first endpoint when complete |
|---:|---:|---:|
| 12 | 4096 | 9669389 |
| 13 | 8192 | 27515051 |
| 14 | 16384 | 63226753 |
| 15 | 32768 | 142888717 |
| 16 | 65536 | 360361607 |
| 17 | 131020 | — |
| 18 | 256570 | — |

The last width-16 word, in left-to-right order, is 0001110110100011, from root 360,360,779 to endpoint 360,361,607. All 65,536 width-16 windows were independently checked by trial division of every odd position (24,885,239 checks) and rebuilding the complete integer row. This audit includes the absence of any intervening prime.

```js
const p=scan(450000000,[12,13,14,15,16,17,18]);
if(JSON.stringify([p.counts,p.first,p.oldnum])!=="[[4096,8192,16384,32768,65536,131020,256570],[9669389,27515051,63226753,142888717,360361607,0,0],23853037]")throw Error("extended census");
const b=audit(p.tables[4],p.ends[4],16);
if(JSON.stringify(b)!=="{\"checked\":65536,\"cells\":24885239}")throw Error("width-sixteen audit");
```

## Separate raw half-gap cap census through 100 million

Keep each original half-gap array before folding. For every admitted literal word, minimize the maximum of its L+31 original half-gaps over all its true prime windows. The sharp universal caps for widths 12,13,14 are **23,27,32**, respectively. Exactly three words require 23 at width 12, reproducing [Littlewood's cap](https://github.com/eliottcassidy2000/math/blob/caed154a8d0875f637735bc8ae8869efbac70517/research/littlewood-gilbreath-sharp-cap-for-all-4096-depth32-words.md); exactly one each requires 27 and 32 at widths 13 and 14. This cap is not an upper bound on arbitrary prime gaps. The full width-14 histogram (cap to number of words whose minimum equals it) is `{"7":4,"9":4,"10":3,"11":18,"12":29,"13":41,"14":99,"15":609,"16":437,"17":740,"18":2113,"19":1592,"20":2298,"21":3973,"22":1510,"23":1020,"24":1248,"25":348,"26":120,"27":135,"28":20,"29":12,"30":9,"31":1,"32":1}`.

To reproduce it, preserve a copy raw of A immediately before differencing in scan. For each qualifying window in the loop at terminal index i and word width l, before checking whether the table entry is already filled, update that word's minimum cap with the maximum of raw[i-l+1],…,raw[i+depth-1]. A repeated word can improve its cap even though it does not change its first endpoint.
