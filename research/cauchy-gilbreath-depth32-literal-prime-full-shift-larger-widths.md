# Literal depth-32 prime words: full coverage through width fourteen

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
