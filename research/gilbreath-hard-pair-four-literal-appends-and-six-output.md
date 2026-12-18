# A literal four-step continuation and a sharp pinned three-step match

Extend [Euler’s first literal two- and three-step matches](https://github.com/eliottcassidy2000/math/blob/9f792f66b2e72fc6f2f01d08fc4741e69be3abf3/research/gilbreath-hard-pair-literal-two-and-three-step-witnesses.md) for the old width-six gap words A=(1,2,1,2,3,1) and B=(3,2,1,2,3,1). An exact targeted tuple sieve through **20 billion** (old starting prime cutoff) finds 385 A occurrences and 496 B occurrences. Of their pairs, 73 match at least three next half-gaps, three match four, and none match five. The earliest literal four-step match, ordered by the larger endpoint of the matched portion, is:

```
A at 5,560,758,011:
5560758011,5560758013,5560758017,5560758019,5560758023,
5560758029,5560758031,5560758041,5560758043,5560758059,
5560758079,5560758107
B at 769,701,607:
769701607,769701613,769701617,769701619,769701623,
769701629,769701631,769701641,769701643,769701659,
769701679,769701683
```

Both real continuations begin **(5,1,8,10)**, then split into 14 and 2. This is not an alternating word and not yet long enough for separation at the far end.

## The pinned upper bound of three is attained

A beginning at 11 and B beginning at **626,927,437** share **(3,2,1)**, then split into 2 and 27. The B row is
```
626927437,626927443,626927447,626927449,626927453,626927459,
626927461,626927467,626927471,626927473,626927527.
```
Its start is 4 modulo 11, so it is an actual **nonmovable** pair under the [complete old-union exception](https://github.com/eliottcassidy2000/math/blob/1198c275ecd26103abb437c482d84c7f2ff6c4e3/research/gilbreath-hard-pair-complete-small-prime-exception.md). The old proof capped every such pair at three; the bound is now attained unconditionally with the odd/even/odd parity schedule. This was also the earliest odd-first alternating length-three match in the scan, by the larger endpoint.

## What the next two matching steps would buy

The left records are L_A=(1,1,0,0,0,1) and L_B=(3,1,0,0,0,1). Along the leading causal diagonal, the sixth far-end output is the repeated fold of the *first* probe x through L, independent of the other five inputs. This follows directly by tracing the diagonal: the adjacent value at each update is the next old left difference apex. Thus for x≥5 the two sixth outputs are exactly x−3 and x−5. The literal four-step witness, whose first probe is 5, would therefore separate on the sixth append with outputs 2 and 0 if two further *literal common* gaps could be found at starts realizing that prefix.

At the original relative spacing of this four-step witness, −4,791,056,404, a cap-ten shared suffix through length six has exactly nine prime-wheel possibilities:
```
(2,7),(2,9),(2,10),(5,4),(5,7),(5,9),(9,2),(9,3),(9,5).
```
This tests the union of both shifted site sets, not merely the each-side wheels. The actual fifth half-gaps at the witness are not common. The nine words are possible after *joint translation* in the admissibility sense, not verified literal occurrences.

The same diagonal also separates three synthetic control conventions. Without a parity requirement the exact minimum shared all-wheel cap is 6 and the earliest output is at 6 (13 admissible separating words, including (5,1,2,6,1,6)); at cap≤5 the whole extension tree is empty by length five, even without the parity constraint. An even-first alternating drive instead needs cap 8 and can separate at 6, for example (8,7,6,3,2,3). At cap 7 the only even first step is 6 and it has no admissible odd successor. The previously established odd-first alternating result is cap 6 and deadline 9. This distinguishes the arithmetic restriction on available controls from the six-step propagation delay.

## Sieve and check

The targeted sieve enumerates old starts in the 23-primorial wheel. A start above 199 is necessarily in this wheel if all old selected sites are prime. The finitely many smaller starts are tested separately. Additional residue filters and a strong probable-prime test are used only to **reject composite candidates**. Every left-over marked site and every claimed next prime is then checked by all trial factors through its square root; all unmarked intervening sites are also tested. Therefore the full census and earliest claims are exact and the single-base screen introduces no probable primes. The more familiar segmented sieve is only needed to compare costs, not to certify this result.

Three other lenses: [balanced two-anchor decoding](https://github.com/eliottcassidy2000/math/blob/e53e8e376cc7b96e7ea62d7c767d04968c56c6a3/research/gilbreath_two_anchor_balanced_wheel_code_decoder_20261215.md) distinguishes movable arithmetic pattern from pinned data; [runner Jacobian quadratic probe](https://github.com/eliottcassidy2000/math/blob/e53e8e376cc7b96e7ea62d7c767d04968c56c6a3/05-knowledge/results/session169_runner_jacobian_20261103/quadratic/NOTE.md) motivates retaining the causal diagonal rather than all unrelated reads; [erased multinomial digit budgets](https://github.com/eliottcassidy2000/math/blob/e53e8e376cc7b96e7ea62d7c767d04968c56c6a3/05-knowledge/results/fermat_erased_multinomial_digit_split_distances_20261211.md) distinguish a verified short register from a complete decode.

```js
const N=20_000_000_000, A=[0,2,6,8,12,18,20], B=[0,6,10,12,16,22,24];
const mark=new Uint8Array(Math.ceil(Math.sqrt(N+10000))+1), primes=[];
for(let p=2;p<mark.length;p++)if(!mark[p]){primes.push(p);for(let x=p*p;x<mark.length;x+=p)mark[x]=1;}
function trial(n){if(n<2)return false;for(const p of primes){if(p*p>n)return true;if(n%p===0)return n===p;}throw Error("trial bound");}
function screen(n){
 if(n<2)return false;
 for(const p of [2,3,5,7,11,13,17,19,23,29,31])if(n%p===0)return n===p;
 const N=BigInt(n);let d=N-1n,r=0;while((d&1n)===0n){d>>=1n;r++;}
 for(const a0 of [2n]){let a=a0,u=1n,k=d;while(k){if(k&1n)u=u*a%N;a=a*a%N;k>>=1n;}
 if(u===1n||u===N-1n)continue;let yes=false;for(let j=1;j<r;j++){u=u*u%N;if(u===N-1n){yes=true;break;}}if(!yes)return false;}
 return true; // only a rejection screen, all survivors verified by trial division
}
function occurrences(S){
 const H=[],m=223092870;
 let residues=[1],M=2;for(const p of [3,5,7,11,13,17,19,23]){
   const r=[];for(const a of residues)for(let j=0;j<p;j++){const b=a+j*M;if(S.every(x=>(b+x)%p))r.push(b);}
   residues=r;M*=p;
 }
 if(M!==m)throw Error("wheel");
 const filters=primes.filter(p=>p>=29&&p<=199).map(p=>[p,Array.from({length:p},(_,a)=>S.every(x=>(a+x)%p))]);
 const pts=new Set(S), mid=Array.from({length:S.at(-1)/2+1},(_,i)=>2*i).filter(x=>!pts.has(x));
 function test(s,small=false){
   if(!small&&filters.some(([p,w])=>!w[s%p]))return;
   if(!S.every(x=>screen(s+x))||!S.every(x=>trial(s+x)))return;
   if(mid.some(x=>screen(s+x)&&trial(s+x)))return;
   const tail=[], endpoints=[];
   let p=s+S.at(-1);for(let j=0;j<12;j++){let x=p+2;while(!(screen(x)&&trial(x)))x+=2;tail.push((x-p)/2);endpoints.push(x);p=x;}
   H.push({s,tail,endpoints});
 }
 for(let s=3;s<=199;s+=2)test(s,true);
 for(const a of residues)for(let s=a;s<=N;s+=m)if(s>199)test(s);
 return H.sort((a,b)=>a.s-b.s);
}
const U=occurrences(A),V=occurrences(B),best={},counts={};
for(const a of U)for(const b of V){
 let k=0;while(k<a.tail.length&&a.tail[k]===b.tail[k])k++;
 const alt=a.tail.slice(0,k).every((v,i)=>v%2===1-i%2);
 for(let j=1;j<=k;j++){const n=Math.max(a.endpoints[j-1],b.endpoints[j-1]);const w=a.tail.slice(0,j);const x={a:a.s,b:b.s,w,n,next:[a.tail[j],b.tail[j]]};for(const kind of ["any",...(w.every((v,i)=>v%2===1-i%2)?["oddFirst"]:[]),...(w.every((v,i)=>v%2===i%2)?["evenFirst"]:[])]){const key=kind+":"+j;counts[key]=(counts[key]||0)+1;if(!best[key]||n<best[key].n)best[key]=x;}}
}
const out={N,number:[U.length,V.length],best,counts};if(U.length!==385||V.length!==496||counts["any:4"]!==3||counts["any:5"]||best["any:4"].a!==5560758011||best["oddFirst:3"].b!==626927437)throw Error("census");
const PP=[3,5,7,11,13], aw=[1,2,1,2,3,1], bw=[3,2,1,2,3,1];
function allowed(w){
 return [aw,bw].every(old=>PP.every(p=>{let r=0,seen=new Set([0]);for(const x of [...old,...w]){r=(r+x)%p;seen.add(r);}return seen.size<p;}));
}
function words(cap,ar,depth){
 let L=[[]];for(let d=0;d<depth;d++)L=L.flatMap(w=>Array.from({length:cap},(_,i)=>i+1)
   .filter(x=>!ar||x%2===d%2).map(x=>[...w,x]).filter(allowed));
 return L;
}
if(words(5,false,5).length||words(6,false,6).filter(w=>w[0]>=5).length!==13||
   words(7,true,2).length||words(8,true,6).filter(w=>w[0]>=5).length!==2)throw Error("admissible controls");
console.log(out);

```
