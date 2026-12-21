# Actual-prime fibres and exact fault budgets near a dyadic Gilbreath row

**Scope.** This extends the archived [three-window rank theorem](https://github.com/eliottcassidy2000/math/blob/2a8cbcbfca6c5625f98f87b341e01b833e176ca6/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md) and [ragged rank recursion](https://github.com/eliottcassidy2000/math/blob/67eb9dd69d99dae9c446c49ab43b2b822af998fc/research/hardy-gilbreath-near-dyadic-ragged-gap-pascal-rank.md) in a different direction: actual consecutive primes attain the full model fibre with the same two named shores and start phase, and the fibre has a sharp fixed-read fault budget on a family of depths. This is not a bound on Gilbreath's wall.

## Two shores and the missing seam

Write D=(1+E) on binary words with forward shift E. On the actual normalized primes a_i=(p_i-1)/2, the parity of the d-th iterated absolute differences is exactly D^d a. Fix P=2^k, s<P, d=P-s, and read L bits from the output y at depth d. The raw tape has d+L sites. Read its shores [0,L) and [d,d+L), with s<=L<=d-s. Then all L-s quantities

    (D^s y)_i = a_i + a_(i+P),     0 <= i < L-s,

are known. Their L-s equations give the only restrictions on y for freely varying unseen raw bits. An efficient dual proof: a linear combination of output bits has coefficient polynomial (1+X)^d G with deg G<L. It is supported on the known shores iff it is A+X^d B with deg A,deg B<L. Multiply by (1+X)^s and use (1+X)^P=1+X^P. Since deg[(1+X)^s A]<d, the low and high supports separate, giving G=(1+X)^s A and B=X^s A. Conversely every A of degree <L-s gives such a relation. This also proves any s coordinates that determine a length-s initial condition suffice; in particular the first s output bits suffice and are independent in the model. The same polynomial proof works in characteristic p at P=p^k for *linear* differences, not for actual absolute folds at odd p without a sign record.

## Exact read budget for s=h-1, h a power of two

For fixed shores, two candidate output lanes differ by a solution of D^(h-1)v=0 on the lane. Because (1+X)^(h-1)=1+X+...+X^(h-1) over F2, the solution is a repeated h-bit word of even parity: D^(h-1)v=0 says that each h-block sums to zero. Subtract consecutive equations to get period h and use the first equation for even parity. The same description holds at L=h-1 by uniquely completing the single missing phase bit. Here h>=2.

In a fixed bank of distinct named output cells, put c_j reads in phase j modulo h. The minimum Hamming distance between legal transcripts is the sum of the two least c_j: any nonzero difference flips at least two phases, and any designated pair can flip. To correct e adversarial wrong bits and s0 erasures, require that sum to be at least b=2e+s0+1. Thus in a long enough lane the exact minimum number of reads is

    h*(b/2)                 if b is even,
    h*((b+1)/2)-1           if b is odd.

For the lower bound, sort the counts. If the smallest is a<=floor(b/2), the other h-1 counts are at least b-a. The expression a+(h-1)(b-a) is minimized in that range at floor(b/2). If the smallest is larger than floor(b/2), every count is at least ceil(b/2). For achievability, use one phase floor(b/2) times and all others ceil(b/2) times. On a finite lane, the exact feasibility criterion remains the sum of the two least phase counts at full readout. The perfect consecutive prime fibre below attains this lower bound even if the possible lanes are restricted to consecutive primes sharing the supplied coarse data.

## Eight actual blocks sharing fourteen raw bits and one wheel phase

Take P=16,s=3,d=13,L=7. All eight blocks have first odd prime 59 mod 60, identical seven-bit shores at offsets 0..6 and 13..19 of the normalized prime-residue tape (combined little-endian mask 5397), and all four P-spaced chord differences equal zero in F2. The parity fibre consists of all even four-phase words repeated to length seven. Each occurs on the actual consecutive prime sequence:

| First three bits (LE integer) | First prime | Seven parity bits (LE integer) | Exact depth-13 normalized differences |
|---:|---:|---:|:---|
| 0 | 2952179 | 0 | 0, 0, 0, 0, 0, 0, 0 |
| 1 | 2189219 | 25 | 1, 0, 0, 1, 1, 0, 0 |
| 2 | 236699 | 42 | 0, 1, 0, 1, 0, 7, 0 |
| 3 | 2156939 | 51 | 9, 1, 8, 0, 1, 1, 10 |
| 4 | 2228519 | 76 | 0, 2, 1, 1, 0, 0, 3 |
| 5 | 1370099 | 85 | 1, 0, 1, 0, 1, 2, 1 |
| 6 | 208499 | 102 | 0, 1, 1, 0, 0, 1, 1 |
| 7 | 1055039 | 127 | 3, 3, 1, 1, 3, 1, 1 |

The seven positions have phase multiplicities 2,2,2,1. Their distance is three, and no six can correct one erroneous named read. In particular the known shores and phase do not distinguish seven actual zeros from seven odd entries. They are finite bulk windows, not failures of the leftmost Gilbreath assertion. The same exact finite witness is a warning for a prime-run exclusion relying only on these shores.

## Cross-archive translation

* The [Ferrers two-shore Hamilton chart](https://github.com/eliottcassidy2000/math/blob/2b9f3521c652c3ec27cf16409e47d7bca786defe/research/littlewood-chan-pak-one-apex-linear-two-shore-sweep.md) has an exact membership boundary once its central mark is retained. Here the shore data give the exact image equations but do not supply the missing phase marks. This differs both from proving a monotone census for prime starts and from Euler's two-apex product transport.
* In the [centered Collatz splice](https://github.com/eliottcassidy2000/math/blob/69f50b889dbedd3f238c64a27da93278040faa87/research/collatz-long-first-meetings-after-fast-pair-ascent.md), same-address agreement has an explicit boundary and a separate quotient; the finite-difference analogue is to retain the recurrence kernel before identifying the two shores as a complete read.
* The [four-label tournament converse quotient](https://github.com/eliottcassidy2000/math/blob/eb3570f9dbe9d02037be65b64482539990cd7097/research/cubic-parity-fcc-tournament-converse-four-state-quotient.md) has a three-plus-one action on an even binary plane. The four-phase zero-chord seam instead has *eight* states, with the even-weight classes 0, 2 and 4 of sizes 1,6,1. The six pair flips are exactly the minimum phase-distance witnesses, so replacing them by an orbit count would lose the fault bound.
* The [dyadic runner cover](https://github.com/eliottcassidy2000/math/blob/2239f0e88ce9eb6bc303939c3a5b860efb6d9751/research/fermat-lonely-runner-three-physical-grids-eight-movers.md) distinguishes a common lifted register from independent residue matches. The prime windows here share *one* named coarse read across all eight lifts, verified by an exact consecutive sieve rather than by independently aligning residue counts.

## Replay (JavaScript)

```js
function census(){
let max=10000000, composite=new Uint8Array(max), a=[];
for(let p=2;p<max;p++)if(!composite[p]){
 if(p>2)a.push(p);
 if(p*p<max)for(let j=p*p;j<max;j+=p)composite[j]=1;
}
const group=new Map(), witness=[];
let qualifies=0,all=0;
for(let i=0;i+19<a.length;i++){
 let X=0;for(let j=0;j<20;j++)X|=((a[i+j]>>1)&1)<<j;
 if(((X^(X>>16))&15)!==0)continue;
 qualifies++;
 let y=0;
 for(let j=0;j<7;j++){
  let v=0;for(let k=0;k<=13;k++)if((k&13)===k)v^=X>>(j+k);
  y|=(v&1)<<j;
 }
 let phase=a[i]%60, key=(X&127)|((X>>13)<<7), K=key*60+phase;
 let t=group.get(K);
 if(!t){t=Array(8).fill(null);group.set(K,t);}
 const s=y&7;
 if(t[s]===null){
  t[s]={p:a[i],X,y};
  if(t.every(Boolean)){all++;if(!witness.length)witness.push({phase,key,t});}
 }
}
if(!witness.length)throw Error("no witness");
for (const w of witness)for(const k of w.t) {
 let i=a.indexOf(k.p), v=a.slice(i,i+20).map(p=>(p-1)/2);
 for(let t=0;t<13;t++)v=v.slice(1).map((p,j)=>Math.abs(p-v[j]));
 k.actual=v;
 if(v.reduce((s,u,j)=>s+((u&1)<<j),0)!==k.y)throw Error("parity mismatch");
}
return {windows:a.length-19,qualifies,all,witness};}
let z=census();
if(z.windows!==664559 || z.qualifies!==42693 || z.all!==148 ||
   z.witness[0].phase!==59 || z.witness[0].key!==5397) throw Error("census");
console.log(JSON.stringify(z.witness));
```
