# The unscaled minimum inverse on consecutive primes

The [depth-46 wheel theorem](https://github.com/eliottcassidy2000/math/blob/cb430ef4918110e645a5ad3ef596f3f9adaa6617/research/gilbreath-fully-marked-minimum-inverse-wheel-13-depth-46.md) describes admissibility for a translation of the unscaled top-signed tape. On actual **consecutive primes** through 500 million, the deepest occurrence of this restricted family is depth five, attained exactly once. A proof under Dickson's conjecture goes in the other direction: the admissible depth-46 pattern would occur on consecutive primes, not merely on a subsequence with skips.

## Actual consecutive windows

Scan terminal half-gaps h0=2^d+1, then earlier half-gaps in reverse order, checking |h_k−h_(k−1)|=2^(d−k). These conditions recover exactly the prescribed sign words. Taking the adjacent absolute difference of the half-gaps removes the signs and gives consecutive descending powers of two. Taking further differences keeps halving this power progression. In particular at depth four the right diagonal is exactly (17,8,4,2).

The first depth-four window ends at 27,626,561, with labels
`27626453, 27626483, 27626509, 27626527, 27626561`.
The forward gaps are (30,26,18,34), reverse signs −++. Its actual next prime is 27,626,563; half-gap 1 follows the fold path 1→16→8→4→2. This illustrates a bad trial in the interior aperture on actual consecutive primes, without saying anything about the full leading diagonal from prime 2.

Through 100 million, counts at depths 1,2,3,4 are 768,752; 95,191; 7,173; 12. At depth five 15,332 windows have the required last gap and enough preceding odd primes, 227 pass the first sign test, 19 pass two, and one passes three, but none passes all four. At depth six 77 have the required last gap and only one passes the first sign test. The largest prime gap in the scan is 220; depth seven already requires terminal gap 258, excluding all higher depths in this scan.

## Closing the skipped-prime qualifier under Dickson

Translate the marked even offsets into [0,S]. For every unmarked even offset u in that span select its own prime p_u>S. Prescribe the initial translation x≡−u mod p_u, and impose x odd. No marked offset is congruent to u modulo p_u because the whole span is smaller than p_u. These congruences combine into a progression x=x0+A n. At primes dividing A all marked linear forms are units; at other primes the progression is invertible and the forms are jointly admissible exactly as for the original offset set. Dickson's conjecture would give infinitely many prime solutions for the marked forms. For sufficiently large solutions, all unmarked even offsets are composite by construction and all intervening odd offsets give even integers. Therefore the marked primes would be consecutive. This applies to the depth-46 pattern and to any other finite admissible pattern of the same kind. It does not prove that any depth-46 occurrence exists.

## Exact replay

```js
const replay=(()=>{
const N=100000000,P=new Uint8Array((N>>>4)+1);for(let p=3;p*p<=N;p+=2)if(!(P[p>>>4]&(1<<((p>>>1)&7))))for(let j=p*p;j<=N;j+=p*2)P[j>>>4]|=1<<((j>>>1)&7);
const good=Array.from({length:16},()=>[]), near=Array.from({length:16},()=>[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]); const R=new Int32Array(32);let i=0,prev=0,maxGap=0;
for(let p=3;p<=N;p+=2)if(!(P[p>>>4]&(1<<((p>>>1)&7)))){
 if(prev){const v=(p-prev)/2;R[i&31]=v;i++;maxGap=Math.max(maxGap,2*v);
 const w=v-1;if(w>1&&(w&(w-1))===0){const d=31-Math.clz32(w);if(d<=i){let k=0,s="",y=v,start=p;
 for(;k<d;k++){const x=R[(i-1-k)&31];start-=2*x;if(k){const delta=x-y,b=1<<(d-k);if(Math.abs(delta)!==b)break;s+=delta>0?"+":"-";}y=x;}
 near[d][k]++;if(k===d)good[d].push([start,p,s]);}}}
 prev=p;
}
return {maxGap,good:good.map((x,d)=>[d,x.length,x.slice(0,5)]).filter(x=>x[1]),near:near.map((x,d)=>[d,x]).filter(y=>y[1].some(Boolean))};
})();
if(replay.maxGap!==220||replay.good.map(([d,n])=>[d,n].join(":")).join()!=="1:768752,2:95191,3:7173,4:12"||
   replay.good[3][2][0].join()!=="27626453,27626561,-++")throw Error(JSON.stringify(replay));
console.log(replay);
```

## Extension to 500 million: one depth-five occurrence

The exact count of depth-four windows grows to 88. The sole depth-five window has consecutive labels
`395215883, 395215913, 395215939, 395215957, 395215991, 395216057`.
Its forward gaps are (30,26,18,34,66), and the top signs are −−++. Its actual next prime is 395,216,077: half-gap 10 runs through the driver (33,16,8,4,2) as 10→23→7→1→3→1. This contrasts with the first depth-four witness, whose actual append ends at half-height 2. The closest earlier depth-five miss ends at 64,894,187 and has forward gaps (12,26,18,34,66), failing only the leftmost test.

There are 1,024 depth-six candidates with the right terminal gap; six pass the first sign test, none pass the second. No terminal gap matches depth seven (258), despite the maximum gap reaching 282. Depth eight would already require gap 514. These cutoffs only describe the top-signed family in this finite consecutive-prime scan.

```js
const scan=(()=>{
const N=500000000,P=new Uint8Array((N>>>4)+1);for(let p=3;p*p<=N;p+=2)if(!(P[p>>>4]&(1<<((p>>>1)&7))))for(let j=p*p;j<=N;j+=p*2)P[j>>>4]|=1<<((j>>>1)&7);
const good=Array.from({length:16},()=>[]), near=Array.from({length:16},()=>[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]); const R=new Int32Array(32);let i=0,prev=0,maxGap=0;
for(let p=3;p<=N;p+=2)if(!(P[p>>>4]&(1<<((p>>>1)&7)))){
 if(prev){const v=(p-prev)/2;R[i&31]=v;i++;maxGap=Math.max(maxGap,2*v);
 const w=v-1;if(w>1&&(w&(w-1))===0){const d=31-Math.clz32(w);if(d<=i){let k=0,s="",y=v,start=p;
 for(;k<d;k++){const x=R[(i-1-k)&31];start-=2*x;if(k){const delta=x-y,b=1<<(d-k);if(Math.abs(delta)!==b)break;s+=delta>0?"+":"-";}y=x;}
 near[d][k]++;if(d>=5&&k>=4)good[d].push([start,p,s,k,Array.from({length:Math.min(d,i)},(_,j)=>2*R[(i-1-j)&31])]);else if(k===d){if(good[d].length<5)good[d].push([start,p,s]);}}}}
 prev=p;
}
return {maxGap,good:good.map((x,d)=>[d,x.length,x.slice(0,5)]).filter(x=>x[1]),near:near.map((x,d)=>[d,x]).filter(y=>y[1].some(Boolean))};
})();
if(scan.maxGap!==282||scan.near.find(([d])=>d===4)[1][4]!==88||
   scan.good.find(([d])=>d===5)[2][1].slice(0,4).join()!=="395215883,395216057,--++,5"||
   scan.near.find(([d])=>d===5)[1][5]!==1||scan.near.find(([d])=>d===6)[1].slice(0,4).join()!=="0,1024,6,0"||scan.near.some(([d])=>d>=7))throw Error(JSON.stringify(scan));
```
