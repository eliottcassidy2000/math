# Five odd packets suffice sharply for joint 19/641 terminal steering

The [two-sheet exact finisher](https://github.com/eliottcassidy2000/math/blob/2e67dc72ed1f936dc90f62b4c36cca3ae88f7d0e/research/collatz-variable-policy-one-less-digit-and-exact-terminal-budget.md) prescribes either terminal unit mod 3. The [single-clock steering theorem](https://github.com/eliottcassidy2000/math/blob/c3e03bd6ed4157de5598e3245e1363ebbe4daec3/research/collatz-negative-policy-terminal-phase-19-veto-and-641-steering.md) gives a 19 policy with three ternary digits. Combining these requires checking a shared exponent, not running the single-clock policies independently. This is the online game, with no control over the next revealed digit; contrast the [offline phase construction](https://github.com/eliottcassidy2000/math/blob/8cde75fe448f0a91683ab6a0f070be7d88da9846/research/heraclitus_collatz_low_cost_dimension_survives_periodic_terminal_marks.md), which can select the digits.

**Result.** From any ternary unit, with three ternary digits exposed, one can force any prescribed residue modulo 19^r*641^s and either final ternary unit sheet in exactly **five** odd-inverse packets, for all r,s>=1. Five is sharp as a uniform exact horizon. For example at level (19,641), the target (0,0) with sheet 2 has 1,728; 98,496; 69,228; 184,608; 219,222 winning states at exact horizons 1 through 5. The nonmonotonic counts are allowed in the exact-horizon game. This prescribes an arithmetic phase of the actual terminal integer, not its Pell roots or a height comparison with another seed.

## Exact base board

A packet sends N to (2^a N+1)/3. The state comprises n mod 27 (a unit) and x,y mod 19,641. Exponents modulo 18 determine both the ternary move and the first odd clock. For a fixed such exponent class e, the CRT admits **every exponent mod 64 of the same parity**, and no others. Hence attainable coefficients at 641 make one coset of H=<4>, order 32. In the backwards recurrence, intersect the three future ternary lifts at each fixed phase; call the resulting allowed terminal set of 641 phases S for the fixed next residue mod 9 and next phase mod 19. For input y!=0, the action is possible iff the H-coset of 2^(e mod 2)y contains a nonzero 3t−1 with t in S. For y=0 the test instead is 1/3∈S. This compresses each predecessor table to twenty cosets and one zero state, without dropping the phase label.

For a singleton target t at 641, at the first backwards step the only dependence on t is the H-coset of 3t−1, or the zero case. Thus after at least one step the complete backwards board depends on just 21 target types at 641. Across the 19*21*2=798 combinations of first residue, second type and terminal sheet, the first uniform horizon is four in 292 cases and five in 506. In particular every case wins by five. A bound that works uniformly in h steps also works in h+1 by an arbitrary legal initial packet.

## Lift the last two packets without losing the sheet

The orders lift to 18*19^(r−1) and 64*641^(s−1), respectively: at the primes 2 is primitive mod 19 and 2^32=−1 mod 641; modulo their squares 2^18=58 mod 361 and 2^64=354474 mod 641² guarantee one factor per lift. Increasing an exponent by the base period 576 preserves the ternary move mod 27 and the base clock phases. On a unit input at either prime this spans all high-digit lifts of the next phase at that prime. The two high-digit adjustments are independent (their extra periods are powers of distinct odd primes).

On the penultimate base move, its output mod 9 is already known, before the final fresh digit. If the penultimate phase at an odd prime is zero, fix the final exponent component at that prime in advance, compatible with the forced parity and with the desired terminal sheet. This is possible: the final ternary legality and sheet constrain only the exponent modulo 6, and a clock with zero input does not constrain its own exponent at the base prime. In particular if that prime is 19, choose any exponent mod 18 satisfying the mod-6 condition; if it is 641, choose any compatible parity mod 64. To hit target T at the high precision, lift the penultimate zero to (3T−1)2^(−a) modulo that prime power. The input to the penultimate move must be a unit at this prime, since a zero input sends to 1/3, so the lift is available. At primes with nonzero penultimate phase the last packet itself can be lifted to the requested target. CRT combines these choices, preserving the mod-6 final sheet and all named base transitions. If both penultimate phases are zero the two earlier adjustments can still be made together. This yields the upper bound with each delay at most 576*19^(r−1)*641^(s−1). For sharpness at higher precision, the lower-level adversary can still pick every next ternary digit: the visible higher odd-clock residues obey only their deterministic move and are coprime to the free ternary digit condition.

A long bulk policy can stop five packets early and attach this finisher. For fixed prime-power precision the extra cost is bounded independently of the total depth, so the rate is unchanged. Nothing here claims the terminal height is smaller, that the square-root guard passes, or that the lookahead suffices for an arbitrary third clock.

## Exact replay

```js
function joint(t19,t641,sheet,maxh=7){const M=19,P=641,Q=27;const iv641=214,iv19=13;
const A=Array.from({length:27},()=>[]),cos=new Int8Array(P);

const reps=[];cos.fill(-1);for(let x=1;x<P;x++)if(cos[x]===-1){let y=x;const j=reps.length;reps.push(x);for(let i=0;i<32;i++){cos[y]=j;y=y*4%P;}}
let z=1;for(let a=0;a<18;a++){for(let r=1;r<Q;r++)if(r%3){let w=(z*r+1)%Q;if(w%3===0&&w%9)A[r].push([w/3,2**a%M,a%2]);} z=z*2%Q}
const I=(r,x,y)=>(r*M+x)*P+y;let V=new Uint8Array(Q*M*P),counts=[];for(let r=1;r<Q;r++)if(r%3&&(!sheet||r%3===sheet))V[I(r,t19,t641)]=1;
for(let h=1;h<=maxh;h++){const W=new Uint8Array(V.length),B=Array.from({length:9*M*2},()=>new Uint8Array(21));let count=0;
for(let b=1;b<9;b++)if(b%3)for(let x=0;x<M;x++)for(let y=0;y<P;y++)if(V[I(b,x,y)]&&V[I(b+9,x,y)]&&V[I(b+18,x,y)]){
 if(y===iv641)for(let e=0;e<2;e++)B[(b*M+x)*2+e][20]=1;
 else for(let e=0;e<2;e++){const v=(3*y+P-1)%P; B[(b*M+x)*2+e][cos[e?v*321%P:v]]=1;}
}
for(let r=1;r<Q;r++)if(r%3)for(let x=0;x<M;x++){const E=new Uint8Array(21);
 for(const [b,f,e] of A[r]){const T=B[(b*M+((f*x+1)*iv19%M))*2+e];for(let j=0;j<21;j++)E[j]|=T[j];}
 for(let y=0;y<P;y++)if(E[y?cos[y]:20]){W[I(r,x,y)]=1;count++}
}V=W;counts.push(count);if(count===18*M*P)break;
}return counts}
const reps=[428,1,215,216,430,217,4,432,5,6,434,221,435,223,438,225,440,442,452,29,214], tally={4:0,5:0};
for(let x=0;x<19;x++)for(const y of reps)for(const s of [1,2]){
 const c=joint(x,y,s,5); if(c.at(-1)!==219222 || !(c.length in tally))throw Error("horizon"); tally[c.length]++;
}
if(tally[4]!==292||tally[5]!==506)throw Error("tally");
if(joint(0,0,2,5).join()!=="1728,98496,69228,184608,219222")throw Error("witness");
```
