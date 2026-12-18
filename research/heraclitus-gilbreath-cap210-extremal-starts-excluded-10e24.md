# The two extremal cap-210 Gilbreath tapes cannot start by 10^24

The [exact depth-six cap-210 wheel](https://github.com/eliottcassidy2000/math/blob/ef7fd9240c8e12ca4815ad9727b0a9db539265bb/research/gilbreath-depth-six-first-reset-cap210-exact-wheel.md) proves a global 80-gap upper bound for prime starts above 97. Its only 80-gap admissible words are a tape and its reversal. Local admissibility means neither tape is forbidden by a single prime with freely chosen starting residue. It does not imply the allowed choices fit below a specified height.

**Finite theorem.** Neither of those two tapes can have all 81 marked endpoints prime with starting prime at most 10^24. Consequently a run of consecutive depth-six positive-range saturated windows with gaps at most 210, beginning at a prime at most 10^24, has at most **79 gaps, or 73 windows**. This is a bounded-height strengthening, not a global exclusion of the words or a proof of the leading wall. It leaves their conditional large-height realization under Dickson's conjecture untouched.

## CRT certificate

The forward tape starts and ends with three 210s. In between, double each of the pulse heights
```
60,162,150,174,150,36,174,96,84,126
```
and separate the doublets with six 210s. The forward offsets are 0 and its successive partial sums; reverse by reflecting them in the last partial sum 15024. For a prime p let S_p be the residues r for which all r+offsets are nonzero modulo p. For a start greater than 157 this is necessary at every wheel prime used below. We solve the simultaneous congruences, not just their individual admissibility.

Adjoin the primes
```
2,3,5,7,11,13,17,19,23,31,37,29,43,53,41,47,61,67,59
```
to the CRT in that order. The forward and reverse counts are both 2 after the first eleven primes, and 1296 after the first sixteen. The complete modulus is 7,858,321,551,080,267,055,879,090, larger than the cap. Keep only least nonnegative residues at most 10^24 in the CRT recursion. This pruning is sound: every way of adding a later modulus replaces r by r+jM for j≥0. At the final modulus every surviving residue is the only possible integer ≤10^24 in its class. There are 712,750 forward and 712,487 reverse candidates at this stage. Filter them by further primes:

| Through prime | Forward | Reverse |
|---:|---:|---:|
| 71 | 160670 | 160350 |
| 97 | 886 | 888 |
| 113 | 27 | 26 |
| 137 | 2 | 5 |
| 149 | 1 | 1 |
| 151 | 0 | 1 |
| 157 | 0 | 0 |

Starts ≤157 cannot be ruled out just by unit tests because a marked prime may equal a wheel prime. Directly sieve through 20,000 and fold actual consecutive gaps starting at each of the 37 primes ≤157. No start there has even two consecutive saturated depth-six windows. This also handles the starts not covered by the older global bound.

## Replay

```js
const X=10n**24n;
const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157];
const base=[2,3,5,7,11,13,17,19,23,31,37,29,43,53,41,47,61,67,59];
const pulse=[60,162,150,174,150,36,174,96,84,126];
const tape=[210,210,210];
pulse.forEach((b,i)=>{tape.push(b,b); if(i+1<pulse.length)tape.push(...Array(6).fill(210));});
tape.push(210,210,210);
const off=[0]; for(const g of tape)off.push(off.at(-1)+g);
function scan(Z){
 const good=new Map(ps.map(p=>[p,Array.from({length:p},(_,i)=>i).filter(r=>Z.every(z=>(z+r)%p!==0))]));
 let S=[0n], M=1n;
 for(const p of base){
   const P=BigInt(p), m=Number(M%P); let inv=1;
   while(inv*m%p!==1)inv++;
   const T=[];
   for(const r of S){
     const v=Number(r%P);
     for(const a of good.get(p)){
       const j=((a-v)*inv%p+p)%p, x=r+BigInt(j)*M;
       if(x<=X)T.push(x);
     }
   }
   S=T; M*=P;
 }
 if(M<=X) throw Error("wrong modulus");
 const initial=S.length, track=[];
 for(const p of ps.filter(p=>!base.includes(p))){
   const keep=new Set(good.get(p)),P=BigInt(p);
   S=S.filter(x=>keep.has(Number(x%P))); track.push([p,S.length]);
 }
 if(S.length)throw Error("survivor");
 return [initial,track];
}
console.log(scan(off),scan(off.map(x=>off.at(-1)-x)));
```
Checking all seven-gap windows of both marked words by direct absolute differences independently confirms the word has the stated 74 saturated windows. The exclusion does not need to sieve or force any unmarked gap interior.