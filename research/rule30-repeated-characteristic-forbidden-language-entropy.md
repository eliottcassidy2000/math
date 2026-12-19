# A forbidden-word bound on the repeated-characteristic Rule 30 trace

[Distinct characteristic labels](https://github.com/eliottcassidy2000/math/commit/421703842cef1d075e0dd2b830d3ef6320f5d630) give fully invertible arbitrary-input read banks. Reusing a label is very different: there is a strict limit on the number of possible transcripts, independently of the choice of seed. This is about the temporal trace along a speed-one characteristic, not a vertical center column and not the full moving trit-tape language.

Write x for the right tail in the moving frame and U(x)_i=x_i XOR (x_(i+1) OR x_(i+2)). The consecutive flip reports are D_t=(U^t x)_0 OR (U^t x)_1. An initial bit on the characteristic and the flip word determine the bit trace, so a factor of at most two converts all the following counts into bit-trace bounds.

## Two short obstructions by hand

A report 0 means the first two tail bits are 00. If a 1 report immediately precedes a 0 report, the row at that 1 begins 11: a row beginning 01 cannot update to 00 as its first output is one, and for a row starting 10 the first output can be zero only if its third bit is 1, which then makes the second output nonzero. This forbids 0110. Indeed after a first 00 the next row starts (a,a OR b,a XOR (b OR c),…), with a,b,c the next initial bits. If that row's report is 1, then either a=1 (and its next row starts 0), or a=0,b=1 (and its next row starts 10). The second 1 therefore cannot precede 0.

Two consecutive zero reports force the first four original bits to vanish. After two steps, for an entrance 0000abcd…, the first two bits are (a,a OR b). If this report is 1 and the following is 0, then a=1 by the preceding test. The first four bits at the 1 must then be 1101: the third is a XOR ((a OR b) OR (a XOR (b OR c)))=0, and the fourth must be one to make the following second output zero. But then the following third output is one, contradicting a second zero report immediately afterwards. Thus 00100 is forbidden.

## Exact language at finite depths and an infinite bound

A word of length L uses exactly the first 2L initial tail slots as its dependency window. Enumerating this window, the support sizes in order L=1,…,11 are
```
2, 4, 8, 15, 27, 48, 85, 151, 268, 462, 788.
```
The prefix/suffix-minimal forbidden counts are 1 at lengths 4,5,8, 2 at length 9, 14 at length 10, 11 at length 11, and zero at the other lengths. The first five words are 0110, 00100, 00001011, 001011110, 011110000.

All lengths, not just L≤11, must avoid those 30 forbidden words, since the same local rule applies at every time. Build a finite automaton of their proper prefixes. From state t append a bit, reject if the result ends in a forbidden word, and otherwise retain its longest suffix among the prefixes. Let A be its edge matrix, including multiplicities. The replay gives 133 states and the exact integer certificate
```
u=A^45·1 > 0,    10000 A u ≤ 17356 u
```
entry by entry. Since 1≤u, induction bounds the number of length-L paths by O((4339/2500)^L). Consequently the upper asymptotic log₂ count per report is at most log₂(4339/2500)<0.796 bits for all seeds. This is a topological upper bound, not an assertion that any input law attains it. The [prior statistical memory calculation](https://github.com/eliottcassidy2000/math/commit/dc0e2b01904771095b857b2247d4b089df07f6f2) establishes a different statement about conditional probabilities.

## Replay (JavaScript)

```js
const F=[],support=[[1]],counts=[];
for(let L=1;L<=11;L++){
  const N=1<<L,S=new Uint8Array(N);
  for(let x=0;x<(1<<(2*L));x++){
    let y=x,w=0;
    for(let j=0;j<L;j++){w=2*w+Number((y&3)!==0);y^=(y>>>1)|(y>>>2);}
    S[w]=1;
  }
  for(let w=0;w<N;w++)
    if(!S[w]&&support[L-1][w>>1]&&support[L-1][w&((N>>1)-1)])
      F.push(w.toString(2).padStart(L,"0"));
  counts.push(S.reduce((a,b)=>a+b,0));support.push(S);
}
const P=[...new Set(F.flatMap(w=>Array.from({length:w.length},(_,i)=>w.slice(0,i))))];
const A=P.map(p=>["0","1"].flatMap(b=>{
  const s=p+b;if(F.some(w=>s.endsWith(w)))return [];
  return [P.indexOf(P.filter(w=>s.endsWith(w)).sort((a,b)=>b.length-a.length)[0])];
}));
const apply=w=>A.map(E=>E.reduce((s,j)=>s+w[j],0n));
let u=P.map(()=>1n);for(let i=0;i<45;i++)u=apply(u);
if(F.length!==30||P.length!==133||u.some(w=>!w)||
   apply(u).some((v,i)=>10000n*v>17356n*u[i]))throw Error("certificate");
```
