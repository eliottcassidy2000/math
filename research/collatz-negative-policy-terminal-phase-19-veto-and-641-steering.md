# Terminal phase after the ternary reveal: 19 vetoes, 41 and 641 steer

The [sharp negative inverse policy](https://github.com/eliottcassidy2000/math/blob/3f44de32c480eefaee350b5960229348e5856546/research/collatz-negative-shadow-sharp-eight-nine-ten-digit-rates.md) prices the number of odd inverses and preserves a terminal ternary unit. This note adds a requested terminal **magnitude residue**. It is a two-ternary-digit reveal game for the steering suffix, not a statement about a prescribed exact integer root, Pell roots, or reaching the phase with extra doublings after the last odd inverse.

A legal packet has a≥1 and sends x to (2^a x+1)/3, a ternary unit. The state is x mod 9 together with x mod M (M coprime to 6). The first determines the forced parity of a. The chosen action fixes the new ternary residue mod 3, and the newly revealed ternary digit ranges over all three lifts mod 9.

## When 3 does not divide the order of 2

For M=11,41,641 the order L is respectively 10,20,64. For any projected transition A=2^a mod M obeying the forced parity, varying the exponent by L keeps the odd-clock transition but runs through all three parity-compatible exponents mod 6. The next ternary residue can therefore be set to either unit 1 or 2, regardless of the old visible state. Thus after the first coefficient (restricted to the initial parity coset), the projected phase graph can use **every** coefficient in <2>. Follow any path in that finite graph by using the current two ternary digits to choose the legal representative of each desired coefficient and the parity for the next step.

Exact full-graph census: from every initial state one can force every prescribed target in **three** packets modulo 11, or **four** modulo 41 or 641. These horizons are sharp as uniform horizons. The numbers of incomplete (initial phase, initial parity) pairs at exact horizons one, two and three are respectively (22,12,0), (82,62,2), and (1282,1282,194). Modulo 41 the two remaining pairs at time three have initial phase zero and miss only 14. The cost is bounded by 3L per packet, hence this suffix can be added to an existing long unit-preserving policy at constant cost in these single clocks.

The census is simply iterating sets of residues from each singleton: at the first step take only a in the correct parity class modulo L; subsequently replace the current set S by all (2^a x+1)/3 mod M with x in S and every a mod L. A test against the phase graph is an adversarial suffix certificate because each chosen outgoing coefficient and *next* parity is implementable before the next digit is revealed.

## When the terminal clock is 19^r

Take M=19^r, r≥1, and c=3^(-1) mod M. The order of 2 is phi(M), divisible by 6 (primitive at 19 and 2^18=58 mod 19²). From a nonzero phase x, any specified target t requires 2^a x=3t−1 mod M. If soluble, divide by the common 19-valuation. The resulting exponent is unique modulo a multiple of six. Within each three-lift fiber over a fixed ternary unit mod 3, exactly **two** lifts can use that exponent and still invert to a unit. The third lift cannot be helped even by an arbitrarily long delay. Phase zero, by contrast, always goes to c.

This gives both exact-time and optional-stopping obstructions. For t≠c, the exact one-packet winning phase fibers are all partial, so exact horizons two and above have no winning states. For t=c, phase zero is the only complete exact one-packet fiber, the exact two-packet fibers are all partial, and all exact horizons three and above have none. If early stopping is allowed, the complete target fibers can persist, but the reachability set stabilizes after one step for t≠c and after two for t=c. Indeed for t≠c the only complete phase fiber stays t. For t=c, phase zero joins c as complete, and all additional phases can only get a partial fiber by aiming at zero. Thus even with an unlimited deadline no target is forceable from every starting state.

For the at-most game, write v=v_19(3t−1) when t≠c (v<r, computed on the residue). The number of winning combined states is
```
6 + 2 phi(19^(r−v)) − 2 [v=0 and t is a unit mod 19].
```
The six initial states already in the target phase are counted once; the subtracted two are precisely the overlap. For t=c the number is 10+2 phi(19^r), out of 6·19^r. The formula was directly replayed at r=1,2; for example mod 19 the counts for targets 0,1,13 are 42,40,46. A receipt that includes any mod-19^r target cannot be made uniformly steerable merely by adjoining the coprime 41 or 641 clock.

This separates a terminal unit, a phase on the actual residue, and a [root observer](collatz-pell-one-bit-adaptive-full-clock.md). The no-go is for online selection with two revealed ternary digits and an endpoint after an odd inverse packet. More lookahead, a specifically known integer, or a final free even tail changes the game; none is ruled out.

## One more ternary digit removes the 19 obstruction at every precision

At three ternary digits the exact finite board mod 19 has 18·19 states. Full backward reachability shows that every target can be forced in **four** packets, even against the newly revealed digit. Exactly the four targets 8,13,15,16 need four in the worst initial state; the other fifteen need three. For target 13 the counts at exact horizons 1–4 are 18,108,288,342. Thus three ternary digits are necessary and sufficient for uniform terminal steering, not a large-lookahead rate surcharge.

This four-packet policy lifts to 19^r for **every r**. Replacing any delay a by a+18j changes neither the ternary transition mod 27 nor the phase mod 19; from a unit phase it sweeps every lift of that next phase mod 19^r, by the order of 2^18. For a target t not congruent to c mod 19, the penultimate phase in a mod-19 plan must be a unit, so lift the last move. For t congruent to c, the penultimate phase is zero and the preceding phase is a unit (zero goes only to c). Choose a legal representative b of the final delay in advance. This is possible because the penultimate ternary residue mod 9 is already fixed by the preceding move and its fresh digit cannot change the final legality. At the penultimate move lift its zero phase to the exact value (3t−1)·2^(−b) mod 19^r. Then apply b. Only one delay needs the extra multiple of 18. Four packets remain sharp uniformly, by reduction to mod 19.

Three-digit replay (phase graph with all three adversarial lifts):
```js
const m=19,p=27,q=9,iv=13;
const U=Array.from({length:p},(_,i)=>i).filter(i=>i%3);
const A=U.map(()=>[]);
let f=1;
for(let a=1;a<=18;a++){
 f=2*f%(p*m);
 for(let i=0;i<U.length;i++){
  const b=(f*U[i]+1)%p;
  if(!(b%3)&&b%9) A[i].push([b/3,f%m]);
 }
}
const four=[];
for(let t=0;t<m;t++){
 let V=new Uint8Array(p*m), n=0,h;
 for(const r of U)V[r*m+t]=1;
 for(h=1;h<=4;h++){
  const W=new Uint8Array(p*m);n=0;
  for(let i=0;i<U.length;i++)for(let x=0;x<m;x++){
   if(A[i].some(([b,f])=>{const y=(f*x+1)*iv%m;
     return V[b*m+y]&&V[(b+q)*m+y]&&V[(b+2*q)*m+y];}))
      W[U[i]*m+x]=1,n++;
  }
  V=W;
  if(n===m*U.length)break;
 }
 if(n!==342)throw Error(t);
 if(h===4)four.push(t);
}
if(four.join()!=="8,13,15,16")throw Error(four);
```
