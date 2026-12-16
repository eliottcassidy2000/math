# The 14-gap collar stops at the next wheel, and its 256-cycle fails sooner

2026-12-16. Start with raw prime-shaped gaps 4 then 6 and continue using A={6,10,12,14}. The [5·7·11 wheel construction](https://github.com/eliottcassidy2000/math/blob/888e3c0f9e7709f8951bcd6b026e085d2dcaa026/research/gilbreath-wheel-minimal-gap-extensions-14-24-and-permanent-reset.md) exhibits an infinite periodic tape with this alphabet and a permanent wall reset. Two tests below keep separate **the entire gap alphabet** and **that one marked physical tape**.

## Exact next-wheel cutoffs

For all endpoint labels coprime to the primes in a listed wheel, the sharp maximum number of gaps **after** the initial 4 (including the prescribed 6) is:

| Wheel primes | Max time after 4 | Number of maximizing starting residues |
|---|---:|---:|
| 3,5,7,11 | infinite | not a finite maximum |
| 3,5,7,11,13 | 240 | 2 |
| 3,5,7,11,13,17 | 234 | 1 |
| 3,5,7,11,13,17,19 | 191 | 1 |

The starting-residue count is modulo the wheel after normalization by the odd raw label convention. Thus the adding-13 statement is stronger than the obvious fact that the old period has nonzero translation mod 13: *no* infinite word on this marked alphabet passes the enlarged wheel. In particular 191 is an unconditional upper bound on this specific run length in actual consecutive primes starting above 19, because all of those primes must avoid the wheel. It is not a statement that any of the wheel optima occurs among primes.

Proof and replay: divide all step sizes by two, use endpoint coordinate i defined by raw endpoint ≡2i mod M, and cut the circle immediately after any block of seven consecutive forbidden cells. Such a block cannot be crossed by any letter ≤7, in either the quotient or the infinite repeating wheel. The maximum forbidden-run sizes for the three finite wheels are 10, 12, and 16. The cut reduces the search to a directed acyclic graph in a single interval: the longest continuation L(i) is the maximum of 1+L(i+a), over legal successors a∈{3,5,6,7}, or zero if none. Check the marked prior site i−2 and next i+3 before crediting the initial 6. A backward sweep computes each exact maximum and permits reconstruction of a maximizing word.

```js
function cap14(P) {
 const M=P.reduce((a,b)=>a*b,1), ok=new Uint8Array(M).fill(1);
 for(const p of P)for(let i=0;i<M;i+=p)ok[i]=0;
 let run=0, block=0,last=0;
 for(let i=0;i<2*M;i++){
   run=ok[i%M]?0:run+1;
   if(run>block){block=run;last=i;}
 }
 if(block<7)return [block,Infinity];
 const f=new Uint32Array(M);let best=0, winners=0;
 for(let j=M-1;j>=0;j--){
   const i=(last+1+j)%M;if(!ok[i])continue;
   for(const a of [3,5,6,7])
     if(j+a<M&&ok[(i+a)%M])f[j]=Math.max(f[j],1+f[j+a]);
   if(j+3>=M||!ok[(i-2+M)%M]||!ok[(i+3)%M])continue;
   const z=1+f[j+3];if(z>best){best=z;winners=0;}if(z===best)winners++;
 }
 return [block,best,winners];
}
const P=[3,5,7,11,13,17,19];
if([5,6,7].map(j=>cap14(P.slice(0,j)).join()).join(";")
   !=="10,240,2;12,234,1;16,191,1") throw Error("wheel");
```

## The particular permanent-reset cycle: 23 gaps is the admissibility cutoff

For the source's deterministic 256-gap witness, append gaps to the initial position 0 and initial gap 4. The first 25 endpoints (24 gaps) are
     
    0,4,10,22,28,34,40,52,64,70,82,88,94,108,118,130,144,150,160,
    172,178,192,202,208,214.
     
At the 24-endpoint prefix (through 208), the missing endpoint residues at 13,17,19,23 are respectively {6,11}, {12}, {5}, and {7,9,14,20,21}. The small wheels are forced safe by construction, and any prime >24 is too large to be filled by 24 endpoints. This prefix is therefore fully prime-tuple admissible. Adding 214 supplies residue 5 mod 19, so **no translate with all endpoints above 19 can realize the first 24 gaps as primes**, even if nonconsecutive primes were allowed. The structural first-visit certificate for the wall coexists with a failed prime valuation at a later, explicitly named portal. Admissibility of the shorter prefix is not an unconditional prime realization.

## Actual consecutive-prime check for the enlarged alphabet

Through 100,000,000 the longest qualifying run after 4 has **12** gaps (unique in this finite range), starting at 34,518,157 before the initial gap. Through 20,000,000 the maximum is 11, at 113899, 140167, and 595267. The scan uses all actual consecutive primes from Eratosthenes. This is the enlarged alphabet, not the [6/12-only census](https://github.com/eliottcassidy2000/math/blob/e3e484e3954d5194261604d2853b4167f985d13a/research/gilbreath-six-twelve-prime-collars-billion-and-trace-alias.md).

```js
function scan(n) {
 const v=new Uint8Array((n>>1)+1);let last=2,old=0,k=0,start=0,best=0,H=[];
 for(let p=3;p<=n;p+=2)if(!v[p>>1]){
   if(p*p<=n)for(let j=p*p;j<=n;j+=2*p)v[j>>1]=1;
   const g=p-last;
   if(!k||(g!==6&&g!==10&&g!==12&&g!==14)){
     k=(old===4&&g===6)?1:0;if(k)start=last-4;
   }else k++;
   if(k>best){best=k;H=[];}if(k===best&&k)H.push(start);
   old=g;last=p;
 }
 return [best,H];
}
if(JSON.stringify(scan(100000000))!=="[12,[34518157]]")throw Error("prime scan");
```

Archive connections: the [normalized first-hit tape](https://github.com/eliottcassidy2000/math/blob/869a2c060ddf3aebeabec8cb4fc414253da8f150/research/gilbreath-capped-wall-optimal-physical-reset-and-immediate-departure.md) prevents mistaking a reset for safety; the [paired phase horizon](https://github.com/eliottcassidy2000/math/blob/db104e3f7835cbbfb4170ae903f0dcb48b80a77a/research/collatz-balanced-packet-steering-and-growing-mark-dimension.md) motivates recomputing the joint clock instead of combining its separate maxima; the [positive recurring prime patches](https://github.com/eliottcassidy2000/math/blob/1ef354165ddc5f8b029ef7d0a803aa044bf88892/research/gilbreath-consecutive-prime-patches-positive-distinct-exact-valuations.md) use a different, non-small alphabet and cannot have their widths carried across. These are finite wheel and named-alphabet bounds, not a Cramér gap bound or a solution of the leading prime-2 wall.
