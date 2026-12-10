# A 36-step Collatz readout removes the fixed graft's 23-phase obstruction

**Status:** exact finite-cylinder statement for the fixed tournament graft counts. Uses the dyadic isometry and odd-prime matrix-phase criterion proved in [the graft's 2/3/5 clocks and 23 obstruction](chan_pak_single_graft_odd_prime_clock_obstructions_20261210.md). The new part is a finite exact certificate for the readout; no claim that 36 is minimal.

Let h_j be the Hamilton-path count after j S225 grafts, starting from the transitive triple rooted at its source. For each E,F≥1, each unit y modulo 3^E, and each z modulo 23^F, infinitely many j have T^36(h_j)≡y mod 3^E and T^36(h_j)≡z mod 23^F. It is enough to use odd-start words with at most two odd steps. The raw seed obstruction h_j≡1 mod16 together with h_j≡8 mod23 remains true: the operation here **chooses a word** when lifting an endpoint pair, not a prescribed bad seed box.

## Finite reduction and lifting proof

Write H=36. For the single-odd word the numerator offset in T^H(x)=(3^s x+B)/2^H is B=1. For a two-odd word with odd times 0 and t (1≤t<H), s=2 and B=3+2^t. The first four bits determine the needed residue of the seed mod16. Inverting those four parity bits gives a dyadic graft phase a modulo 8, by the cited isometry. Higher dyadic bits needed to finish the word refine this to a time class modulo a power of two, still in a.

Modulo 3 use the full matrix period 26 and modulo 23 use 264. An allowed representative J must be regular at both primes: the scalar derivative (K^T−I)K^J x/p in the first coordinate is nonzero mod p. To impose seed residues at high precision we need only the trace (h_J mod9, h_J mod23) in the chosen dyadic phase. At 3, control modulo 9 fixes the low time class modulo 78 after choosing the phase modulo 26; at 23, control modulo 23 retains the phase modulo 264. Enumerate J modulo lcm(78,264)=3432. If a candidate endpoint u=2^H y satisfies u≡3^s h_J+B mod 3^(s+2), then either the desired triadic precision was already attained, or solve uniquely for the rest of the seed modulo 3^(E−s) using the regular phase. The 23-adic seed refinement is always solvable if 2^H z≡3^s h_J+B mod23, because 3^s is a 23-adic unit. The odd time moduli at higher precision have gcd 6 (refine the triadic seed at least modulo 9 if needed), which divides the agreement already guaranteed by J. The 23 time modulus has dyadic part 8, and the triadic time modulus has dyadic part 2, so both agree with the new dyadic time class. Generalized CRT gives an unbounded positive time progression. Taking times sufficiently large discards the dyadic contracting component, exactly as in the cited isometry.

It remains to check the 54 unit residues of 2^H y modulo 81 and the 23 residues of 2^H z modulo 23. For s=1 a compatibility check modulo 27 covers all its refinements modulo 81; for s=2 the modulus is already 81. The following certificate covers all **1,242** boxes. This is a phase-union result: the lost coordinates reappear by varying the permissible two-odd word. It is a stricter test than checking each endpoint prime independently.

## Replay

Node.js. Expected phase sizes `[129,103,115,103,140,138,135,143]` and 1242 boxes.

```js
const K=[[5,-5,27,-22],[1,-1,6,-6],[5,-4,29,-20],[1,-1,7,-6]],Id=K.map((r,i)=>r.map((_,j)=>+(i===j))),X=[[1],[0],[4],[1]];
const mod=(x,p)=>(x%p+p)%p;
const mul=(A,B,p)=>A.map(r=>B[0].map((_,j)=>mod(r.reduce((s,x,i)=>s+x*B[i][j],0),p)));
function pow(k,p){let A=K,B=Id;for(;k;k=Math.floor(k/2),A=mul(A,A,p))if(k%2)B=mul(A,B,p);return B;}
const form=(period,p)=>pow(period,p*p)[0].map((x,i)=>(x-Id[0][i])/p);
const f3=form(26,3), f23=form(264,23), out=Array.from({length:8},()=>new Set()),M=9*23;
let V=X;
for(let j=0;j<3432;j++){
 if(mod(f3.reduce((s,x,i)=>s+x*V[i][0],0),3)&&mod(f23.reduce((s,x,i)=>s+x*V[i][0],0),23))out[j%8].add((V[0][0]%9)*23+V[0][0]%23);
 V=mul(K,V,M);
}
const phases=new Map([1,11,5,7,9,3,13,15].map((r,i)=>[r,i]));
function word(x,h){let w=0,B=0,o=0;for(let i=0;i<h;i++){if(x%2){w|=1<<i;B=3*B+2**i;o++;x=(3*x+1)/2;}else x/=2;}return {w,B,o};}
const found=Array.from({length:81},()=>new Set());
const H=36;
for(let j=0;j<H;j++){
 const s=j===0?1:2,B=j===0?1:3+2**j;
 const first4=1|(j>0&&j<4?1<<j:0);
 const a=[...phases.keys()].find(v=>word(v,4).w===first4);
 if(a===undefined)throw Error("missing word prefix");
 for(const pair of out[phases.get(a)]){
  const v=Math.floor(pair/23),z=pair%23;
  const m=3**(s+2), q=mod(3**s*z+B,23);
  for(let u=mod(3**s*v+B,m);u<81;u+=m)found[u].add(q);
 }
}
if(found.some((r,i)=>r.size!==(i%3===0?0:23)))throw Error("incomplete");
console.log({phaseCounts:out.map(s=>s.size),boxes:found.reduce((s,r)=>s+r.size,0)});
```
