# A 116-gap transition separates the shortest mismatch clock from bounded prime gaps

The [phase-aware literal clock](https://github.com/eliottcassidy2000/math/blob/b72074ad650f95e1a3da8580c6b67b1bb5365246/research/weil-gilbreath-literal-gap-mismatch-phase-clock.md) compares actual consecutive prime gaps to the periodic word (2,6,10), with phases 0,1,2. On the wheel through 13 the matching capacities are (6,6,7), and erasing the start residue after each mismatch gives asymptotic rate 2/15. The optimal pattern alternates two blocks: seven matches in phase 2 (span 46), one mismatch, then six matches in phase 1 (span 36), one mismatch. The lost residue matters if we cap the mismatching gaps.

**Transition bound.** A seven-match block at phase 2 followed by a mismatch and then six matches at phase 1 requires the mismatch to be at least **116**. Its minimum in the wheel model is attained; no actual next-prime occurrence is asserted for the full transition. The reverse transition needs at least 12. This is a calculation on the *marked residue at the end of the run*, not a prohibition on an isolated seven-match run.

Consequently, on any finite segment of actual prime gaps above 13 in which every gap is below 116, the number e of mismatched gaps against (2,6,10) in any alignment satisfies
```
e ≥ max(0,ceil((N−7)/7)).
```
Here N is the total number of gaps. This bound assumes the cap 116 on that segment and is not a Cramér-scale estimate.

## Proof

The phase-2 run uses marked offsets 0,10,12,18,28,30,36,46; the phase-1 run uses 0,6,16,18,24,34,36. In the modulus 30030 their respective sets of admissible starting residues B and A have sizes 18 and 24. For b∈B and a∈A the smallest positive candidate for the first transition is the positive residue a−b−46 mod 30030, with 30030 added if the candidate equals the intended gap 2. Taking the minimum yields 116 (b=19531, a=19693). The reverse formula is b−a−36, excluding the intended gap 6, and has minimum 12.

Split a tape into segments of matches followed by one mismatch and a terminal matching suffix. Each complete segment has length at most seven except a saturated phase-2 segment of length eight. It ends in phase 1. If it is followed by a complete segment, that next segment has length at most six by the transition bound. Pair off the eight and its successor: their combined length is at most fourteen, and pairs are disjoint. The terminal suffix has length at most seven. If the last complete segment is an unpaired eight, it carries surplus one but leaves a phase-1 suffix of length at most six. Thus N≤7e+7 in all cases.

The length-seven run itself occurs on actual consecutive primes: the least start above 13 is **7,032,901**, ending at **7,032,947**. The replay tests the 4,215 allowed starting residues up to and including this start. For each it first tests all eight marked numbers for primality, then every unmarked odd number for compositeness. The displayed start is the only marked-prime survivor in that finite range. This separates an isolated occurrence from the rate and the cross-transition.

The method resembles the [4229 motif's cross-block obstruction](https://github.com/eliottcassidy2000/math/blob/b3509d39a666f207369200c491e062701dfadc43/research/euclid-gilbreath-literal-repeat-wheel-runs.md): marks at two ends constrain the gap joining them. It also uses the [named anchor](https://github.com/eliottcassidy2000/math/blob/33eb8ffad87058eaa2d90f79eef5ede20e7dfef9/research/weil-bsd-quaternion-crossed-anchor-exact-distance-two-snake.md) principle that a shared interface is not independent on its two sides, and the [Pell residual split](https://github.com/eliottcassidy2000/math/blob/97eb53f551652caef199613ac23b0838c8dff249/research/weil-erdos367-pell-full-residual-continuous-log-splits.md) idea of retaining the named modular conditions rather than just their count. No bound on the prime-2 wall or on the unrestricted binary difference runs follows.

## Replay

```js
const M=30030,P=[2,3,5,7,11,13],X=[0,10,12,18,28,30,36,46],Y=[0,6,16,18,24,34,36];
const ok=(a,S)=>S.every(x=>P.every(p=>(a+x)%p));
const residues=S=>Array.from({length:M-1},(_,i)=>i+1).filter(a=>ok(a,S));
const A=residues(Y),B=residues(X);
const chk=(ok,msg)=>{if(!ok)throw Error(msg);};
const delta=(a,b,S,forbid)=>{let d=(b-a-S)%M;if(d<=0)d+=M;if(d===forbid)d+=M;return d;};
chk(A.length===24&&B.length===18,"residues");
chk(Math.min(...B.flatMap(b=>A.map(a=>delta(b,a,46,2))))===116,"forward");
chk(Math.min(...A.flatMap(a=>B.map(b=>delta(a,b,36,6))))===12,"reverse");
const prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
const K=7032901;let hits=[],tested=0;
for(let z=0;z<=K;z+=M)for(const a of B){
 const n=z+a;if(n>K)break;tested++;
 if(X.every(x=>prime(n+x)))hits.push(n);
}
chk(tested===4215&&hits.length===1&&hits[0]===K,"first marked primes");
for(let t=2;t<46;t+=2)if(!X.includes(t))chk(!prime(K+t),"unmarked odd prime");
```
