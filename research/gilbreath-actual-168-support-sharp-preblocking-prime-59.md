# The actual 168-span support can be preblocked exactly at prime 59

The [actual span-168 witness](https://github.com/eliottcassidy2000/math/blob/021896c80cca6ccf10a8ad18c333d1244458c576/research/weil-gilbreath-actual-first-drop-pairs-minimum-through-100-million.md), retaining its observed intervening prime, has 13 marked half-offsets
    S = {0,1,3,25,31,39,43,45,46,48,54,76,84}.
There are 72 unmarked odd positions. The least prime cutoff of a wheel that leaves every marked site eligible and preblocks all 72 others is **59**. This prices some starting phase, not the phase of the actual prime occurrence.

**Upper certificate.** For each row (p,r) below, choose start A ≡ −2r mod p, and A odd.

    (3,2) (5,2) (7,2) (11,5) (13,10) (17,13) (19,2) (23,6)
    (29,15) (31,24) (37,33) (41,28) (43,18) (47,19) (53,34) (59,4)

Every unmarked i in [0,84] has i≡r at some prime; none of the marked i do. CRT gives A=1576170224874036657911 mod 1922760350154212639070. Thus the least positive start in this particular certified class is already above 10^21. The certificate ensures unmarked sites are composite for starts beyond 59, but does not ensure the marked sites are prime.

**Lower certificate through 53.** There is no prime between 53 and 59. Construct all allowed nonempty covers at each prime, exactly one residue allowed per prime. Branch on the uncovered position with the smallest number of currently available options. Each child picks its proposed prime residue and consumes the prime. This is exhaustive: in any completion one of precisely those choices blocks the selected position. The capacity prune only sums each unused prime's largest possible number of still-uncovered positions, so it can never remove a true completion. The replay rejects at the root after 264,932 visited calls.

```js
const S=[0,1,3,25,31,39,43,45,46,48,54,76,84];
const U=Array.from({length:85},(_,i)=>i).filter(i=>!S.includes(i));
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const bits=U.map((_,i)=>1n<<BigInt(i));
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const V=P.map(p=>{
 const R=new Set(S.map(x=>x%p));
 return Array.from({length:p},(_,r)=>R.has(r)?0n:
   U.reduce((m,x,i)=>m|(x%p===r?bits[i]:0n),0n)).filter(Boolean)
   .sort((a,b)=>pop(b)-pop(a));
});
const I=bits.map(b=>V.flatMap((v,j)=>v.filter(x=>x&b).map(x=>[x,j])));
const memo=new Map();
let calls=0;
function cover(m,used){
 if(!m)return true;
 calls++;
 let q=memo.get(used);if(q?.has(m))return false;
 let cap=0;
 for(let j=0;j<P.length;j++)if(!(used&(1<<j))){
  let z=0;for(const x of V[j])if(x&m)z=Math.max(z,pop(x&m));cap+=z;
 }
 if(cap<pop(m))return false;
 let a=null;
 for(let j=0;j<I.length;j++)if(m&bits[j]){
  const z=I[j].filter(([,j])=>!(used&(1<<j)));
  if(!z.length)return false;
  if(!a||z.length<a.length)a=z;
  if(a.length===1)break;
 }
 a.sort(([x],[y])=>pop(y&m)-pop(x&m));
 for(const [x,j] of a)if(cover(m&~x,used|(1<<j)))return true;
 if(!q){q=new Set();memo.set(used,q);}q.add(m);
 return false;
}
if(cover((1n<<BigInt(U.length))-1n,0)||calls!==264932)throw Error(calls);
```

At the actual start A=69074561, factoring each of the 72 unmarked integers by trial division gives a much greater cutoff, **7669**. The bottleneck is half-offset 61: 69074683=7669·9007. This separates the wheel optimum (choose a start class to improve local obstructions), the least factors at one observed start, and the genuine occurrence of all desired primes. The same distinctions apply in the [span-106 preblocked phase census](https://github.com/eliottcassidy2000/math/blob/d8049ff7f91b52d9124a0a12ce21170e70b99146/research/littlewood-gilbreath-span106-preblocked-phases-no-prime-tuple-1e18.md).
