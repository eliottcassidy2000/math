# Seven actual hot two-valued depth-eight blocks below one billion

Extending [Euclid’s census through one hundred million](https://github.com/eliottcassidy2000/math/blob/93385b64abde502b0d31d6056c6ebe3e7b7f31e1/research/euclid-gilbreath-actual-prime-two-valued-dyadic-census-100m.md), there are **exactly seven** hot two-valued depth-eight windows of consecutive primes ending at or below 10^9. Five are new beyond the earlier cutoff. None has exactly two short gaps. There are **no** hot two-valued windows at depths 16 or 32 in this range. All seven acquire a third gap size on either one-step flank, so none persists at the same palette through one more real prime on either side.

| Start prime | End prime | Gap sizes | Short count | Depth-eight apex | Previous, next gap |
|---:|---:|---:|---:|---:|---:|
| 45105337 | 45105481 | 6, 24 | 4 | 18 | 26, 12 |
| 47941429 | 47941507 | 6, 12 | 5 | 6 | 20, 4 |
| 124719559 | 124719649 | 6, 12 | 3 | 6 | 50, 10 |
| 143631883 | 143632009 | 6, 18 | 3 | 12 | 20, 78 |
| 224570641 | 224570767 | 6, 18 | 3 | 12 | 14, 4 |
| 358673149 | 358673281 | 12, 18 | 5 | 6 | 8, 10 |
| 400461067 | 400461199 | 12, 18 | 5 | 6 | 26, 10 |

Thus the shortest actual span at depth eight in this range is 78, still above the [wheel minimum 72](https://github.com/eliottcassidy2000/math/blob/43796b7c1c9dd7b17a61e1385c6970997b0b5587/research/shannon-gilbreath-two-valued-global-shortest-wheel-spans-at-eight-and-sixteen.md). Both (6,18) depth-eight blocks have span 126, and there is still no actual depth-sixteen occurrence of that locally admissible palette. The flank test is the actual-prime comparison to the [paired-persistence model](https://github.com/eliottcassidy2000/abstract-structures/blob/6d7e218cd310d86748382b388ca352ea368261c1/abstract-concepts/gilbreath-many-short-dyadic-persistence-pairing-and-run-cap.md); third gap sizes stop the two-value premise, not necessarily the next integer apex. Neither absence within this interval nor the wheel model establishes a general bound on actual primes.

## Evidence and replay

The prime count including 2 was 50,847,534 and the largest observed gap was 282. For depth four the short-count histogram (1,2,3,4) is (142,4796,7468,26); at 10^8 it reproduces (12,708,1089,4). I independently trial-divided every integer in each of the seven intervals and checked both flank gaps, then iterated the absolute differences directly. The words for independent verification:

```
45105337: 6,24,24,6,24,6,6,24,24
47941429: 12,6,12,12,6,6,6,12,6
124719559: 12,6,12,12,6,12,12,12,6
143631883: 6,18,6,18,18,18,6,18,18
224570641: 18,18,6,18,18,18,6,18,6
358673149: 18,12,18,12,12,18,18,12,12
400461067: 12,12,18,12,12,18,18,12,18
```

The hot endpoint test is exact for a two-value word: after one row divide all entries by B−A, giving a binary row; then the absolute difference equals XOR. Together with endpoint reduction, dyadic Pascal parity leaves only the original two endpoints. The sieve discards a candidate as soon as a third gap value occurs. Read window endpoints as actual consecutive primes, not a selected prime tuple.

```js
const N=1000000000, bits=new Uint32Array(Math.floor(N/64)+1);
const set=n=>bits[n>>>6]|=1<<((n>>>1)&31),bad=n=>bits[n>>>6]&(1<<((n>>>1)&31));
for(let p=3;p*p<=N;p+=2)if(!bad(p))for(let j=p*p;j<=N;j+=2*p)set(j);
const ts=[4,8,16,32], buckets={}, wins={}, early={};let prev=2,ring=new Uint32Array(64),z=0,max=0;
for(let p=3;p<=N;p+=2)if(!bad(p)){
 let gap=p-prev;prev=p;max=Math.max(max,gap);ring[z&63]=gap;z++;
 for(let t of ts){
  if(z<=t)continue;let l=z-t-1,x=ring[l&63],y=gap;if(x===y||x%2||y%2)continue;
  let A=Math.min(x,y),B=Math.max(x,y),i=l+1,k=1,span=x+y;
  for(;i<z-1;i++){let v=ring[i&63];if(v===A)k++;else if(v!==B)break;span+=v;}
  if(i!==z-1)continue;const key=t+":"+k;buckets[key]=(buckets[key]??0)+1;
  if(p<=100000000)early[key]=(early[key]??0)+1;
  if(t>=8)(wins[t]??=[]).push({A,B,start:p-span,end:p,k,word:Array.from({length:t+1},(_,j)=>ring[(l+j)&63])});
 }
}
if(z+1!==50847534||max!==282||(wins[8]??[]).length!==7||wins[16]||wins[32])throw Error("census");
console.log({z,max,buckets,early,wins});
function prime(n){if(n<2||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
for(const s of wins[8]){
 let p=[];for(let n=s.start;n<=s.end;n++)if(prime(n))p.push(n);
 let row=p.slice(1).map((x,i)=>x-p[i]);if(String(row)!==String(s.word))throw Error("trial");
 while(row.length>1)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
 let l=s.start-1,r=s.end+1;while(!prime(l))l--;while(!prime(r))r++;
 console.log(s.start,row[0],s.start-l,r-s.end);
}
```

## Archive moves

- [Intervening-prime height census](https://github.com/eliottcassidy2000/math/blob/b7aeaa9cbc89f0e67dd8633fc1fd254ce72c34db/05-knowledge/results/littlewood_gap16_intervening_prime_height_census_20261212.md): additional primes change the word before its apex is read. That motivated independent trial division of the whole interval, not just the listed ten sites.
- [Physical cap and binary windows](https://github.com/eliottcassidy2000/math/blob/4764d24965db046dec8c366950f0e268380a3191/research/hardy-gilbreath-actual-short-gap-run-lengths-and-binary-windows.md): distinguish the wheel ceiling from the observed physical maximum. Here the difference already appears in the depth-eight span and the absence of a depth-sixteen occurrence.
- [Repunit tournament census](https://github.com/eliottcassidy2000/math/blob/b1c598b6fa9430a3e9a812bcd619350db8ea74fb/04-computation/experiments/repunits_hyp9357_20261021/three_arc_census.out) separates a sparse observable from the much larger carrier. Here oriented actual windows are counted once per starting prime, not merged merely because their spans or apexes match.
