# Both endpoint words and the Euler repeat type can agree while primes cool differently

[Parmenides's balanced endpoint example](https://github.com/eliottcassidy2000/abstract-structures/blob/0ef654d19054468505b94066c3c3cb8dbba74e06/concepts/exact-vs-noisy-traces/gilbreath-balanced-coarse-code-and-integer-heat.md) fixes both mod-4 endpoint words and rank phase but does not require a fixed Euler repeat type. The [two-missed-label comparison](https://github.com/eliottcassidy2000/math/blob/bc89d841ac20fb7d7dd611b9e40fac25d45eaf17/research/heraclitus-gilbreath-two-missed-euler-repeat-shapes.md) fixes only the lane mask. Here is a pair fixing both endpoint words, repeat type, and first residue mod 16 together.

| First prime | Last prime | First and last words | Repeat shape | Cooling depth | Half-gap apex |
|---:|---:|:---|:---|---:|---:|
| 73,600,493 | 73,601,189 | 01111010, 10101110 | two double labels | 25 | 0 |
| 503,566,109 | 503,566,997 | 01111010, 10101110 | two double labels | never | 24 |

Each interval contains exactly 40 consecutive primes. The parity bit is (p>>1)&1. Both initial primes are 13 mod 16. Their lane mask in bit-zero-first integer notation is 94 XOR 117 = 43. Their missing and repeated labels are different: respectively missing {3,5}, doubled {4,28}; missing {0,16}, doubled {23,25}. The start rank phases (odd-prime rank from 3, modulo 8) are 5 and 3, so rank phase is **not** held fixed by this pair. The hot block's last three half-gap rows are [1,0,25], [1,25], [24].

A segmented sieve through 600 million using each complete 40-prime block found respectively 32 full tours, 429 one-defect doubly repeated blocks, 160 tripled-label blocks, and 1890 two-doubled blocks. Grouping these by repeat shape and both endpoint words gives the witness above; adding rank phase produced no hot/cold pair in that bounded sample. The claim of the displayed collision does not rely on the full sieve; the following direct replay tests it. This is a finite diagnostic, not a counterexample at the prime-2 wall.

```js
function prime(p){for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return true;}
function tape(a,b){
 const P=[];for(let p=a;p<=b;p+=2)if(prime(p))P.push(p);
 if(P.length!==40)throw Error("not 40 primes");
 const x=P.map(p=>(p>>1)&1), counts=Array(32).fill(0);
 for(let j=0;j<32;j++){
  let z=x[j]^x[j+8];
  for(let r=1;r<=4;r++)for(let m=8-r,k=m;;k=(k-1)&m){
   z^=x[j+((r+k)%8)]<<r;if(!k)break;
  }
  counts[z]++;
 }
 let row=P.slice(1).map((p,i)=>(p-P[i])/2),d=0,cool=null,tail=[];
 for(;;){
  if(cool===null&&Math.max(...row)<=1)cool=d;
  if(row.length<=3)tail.push(row);
  if(row.length===1)break;
  row=row.slice(1).map((u,i)=>Math.abs(u-row[i]));d++;
 }
 return [x.slice(0,8).join(""),x.slice(32).join(""),cool,tail,
  counts.flatMap((y,i)=>y===0?[i]:[]),counts.flatMap((y,i)=>y===2?[i]:[])];
}
console.log(tape(73600493,73601189),tape(503566109,503566997));
```
