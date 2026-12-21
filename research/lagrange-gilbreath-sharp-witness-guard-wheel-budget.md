# Exact guard costs for the first all-wheel sharp 16-gap witnesses

[Littlewood's cutoff](https://github.com/eliottcassidy2000/math/blob/d9d9ac7d3cdc3487898743cbaf0744a0bff78a24/research/littlewood-gilbreath-two-wheel-shifted-power-two-cutoff.md) and [Euclid's scale-three lift](https://github.com/eliottcassidy2000/math/blob/32db7c075741dabedeb5dd31e671004ff39492c5/research/euclid-gilbreath-two-wheel-sharpness-full-wheel-lift.md) give 14 all-wheel-admissible hot witnesses with three 6s and thirteen 150s. The span is 1968, and there are 17 protected prime positions. This note charges CRT guards for making the other offsets composite, within a specified two-tier construction.

For each prime p≤K fix one start residue avoiding all protected positions. Beyond the small wheel, allow only fresh primes greater than the span. Such a prime can guard at most one remaining offset, and a distinct prime for each remaining offset always suffices. Therefore the exact number of fresh guards in this construction is the number of unguarded offsets after optimizing the small-wheel phases. This does not optimize over guard primes in the omitted interval (K,1968].

| K | Minimum fresh guards | Number of optimal short-gap triples |
|---:|---:|---:|
| 3 | 640 | 14 |
| 5 | 509 | 14 |
| 7 | 434 | 14 |
| 11 | 392 | 12 |
| 13 | 359 | 10 |
| 17 | 335 | 10 |
| 19 | 313 | 6 |
| 23 | 296 | 6 |
| 29 | 283 | 6 |

At K=29 there are exactly 18 optimal (word, start-phase) pairs. The six words have zero-based short-gap positions (3,4,10), (5,6,10), (5,7,10), (5,8,10), (5,9,10), and (5,11,12). Each successive table entry is independently reoptimized; it is not a greedy extension of a chosen residue. For (3,4,10), a winning phase is the single congruence
```
start ≡ 631618781 (mod 6469693230).
```
Littlewood's illustration (0,4,10) remains sharp for cooling but needs 288 fresh guards at K=29. Thus equal apex and equal span do not price the adjacency work. Reversal S↦1968−S acts on the phase by a↦−a−1968 and preserves every guard count, explaining the reflected pairs of optima.

After choosing fresh primes, CRT gives a progression. Its 17 protected forms are admissible: primes in the forced modulus avoid all 17 by construction, while primes not in the modulus have invertible progression slope and the original word passes every unanchored wheel. Dickson's conjecture would realize the word infinitely often as actual consecutive primes; this computation does not supply a prime occurrence or an unconditional adjacency result.

## Exact replay

The even offsets are 2x, 0≤x≤984; the odd offsets are already guarded by parity. Each bit mask encodes one physical offset, so a set union cannot double-count overlap.
```js
const ps=[3,5,7,11,13,17,19,23,29],N=985;
const b=Array.from({length:N},(_,i)=>1n<<BigInt(i)),ALL=(1n<<BigInt(N))-1n;
const R=ps.map(p=>Array.from({length:p},(_,q)=>
 b.reduce((m,t,x)=>(2*x+q)%p===0?m|t:m,0n)));
function pc(m){const s=m.toString(2);return s.length-s.replace(/1/g,'').length;}
const rows=[];
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)for(let k=j+1;k<16;k++){
 const marks=[i,j,k],S=[0];
 for(let x=0;x<16;x++)S.push(S.at(-1)+(marks.includes(x)?3:75));
 const W=S.reduce((m,x)=>m|b[x],0n),A=R.map(v=>v.filter(m=>!(m&W)));
 if(A.some(v=>!v.length))continue;
 const best=ps.map(()=>N),ties=ps.map(()=>0);
 function visit(j,m){
  if(j===ps.length)return;
  for(const v of A[j]){const z=m&~v,c=pc(z);
   if(c<best[j]){best[j]=c;ties[j]=0;}
   if(c===best[j])ties[j]++;
   visit(j+1,z);
  }
 }
 visit(0,ALL^W);rows.push({marks,best,ties});
}
const lows=ps.map((_,j)=>Math.min(...rows.map(r=>r.best[j])));
const winners=rows.filter(r=>r.best[8]===283);
if(rows.length!==14||String(lows)!=='640,509,434,392,359,335,313,296,283'
   ||winners.length!==6||winners.reduce((a,r)=>a+r.ties[8],0)!==18)throw Error('guard frontier');
```

This is a finite [overlap-budget analogue to CRT anchor selection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md): the admissible phases glue independently, but their coverage **does not add**, because a forbidden position may be hit by several primes.
