# Sharp isolation below the first eight persistent binary phases

Combine [Gauss's binary limsup–liminf duality](https://github.com/eliottcassidy2000/math/commit/e7bb630a5ce904c9f01f9a538d11e122c6035852) with [Euclid's nine binary open-cell certificates](https://github.com/eliottcassidy2000/abstract-structures/commit/91736087f6d160a8b66a4ed92b1b4daec17ec87b). This sharpens [Euler's third-phase isolation strip](https://github.com/eliottcassidy2000/math/commit/f13c6b8a5a8b14b4e34acfd10334fc2546bda857). It applies to the grid disagreement (an O(1/N) boundary correction would not affect either limit), not to arithmetic prime blocks.

Let a_k be the centered peak of the k-th binary Thue–Morse cycle and d_k=2−4a_k its persistent disagreement. For every 1<=k<=8, any phase with liminf disagreement **strictly greater than d_(k+1)** eventually enters one of the first k nonzero cycles. In particular equality at d_k forces eventual entry to the k-th cycle. The lower threshold is sharp, because the (k+1)-st cycle realizes equality. Explicitly, the sharp gaps below the third and fourth levels are respectively

    6/17 − 90/257 = 12/4369,
    90/257 − 22950/65537 = 180/16843009.

Indeed terminating phases have liminf zero. For all others Gauss converts the strict inequality to limsup disagreement <2a_(k+1), and Euclid's open-cell graph at that (k+1)-st ceiling has only simple recurring components for earlier cycles. Finite graph dynamics eventually stays in one component, and expansion gives a single periodic realization of a given periodic itinerary. This is stronger than transferring only the list of attainable numbers: it transfers the eventual-cycle conclusion.

## Independent folded-floor replay

One can also place the hole directly below u=1−2a_(k+1) in F(u)=min(2u,1−2u) on [0,1/2]. Add the threshold's forward orbit plus 0,1/4,1/2 to the integer cut set. Points on those cuts eventually visit the threshold or zero, so a tail strictly above the threshold uses open cells only. At levels 2–9 the folded graph has 3,5,9,17,33,65,129,257 cells respectively. Its cyclic components are simple, of lengths 1,2,4,…,2^(k−2) at level k, and the earlier folded periodic witnesses fill them. Their two signed lifts give the corresponding signed cycles.

```js
function audit(k){let l=2**k,w=0n;for(let j=0;j<l;j++){let bit=0;for(let x=j;x;x&=x-1)bit^=1;w=2n*w+BigInt(bit);}
const q=(1n<<BigInt(l))-1n, M=4n*q,L=4n*(q-2n*w), F=x=>{let y=2n*x;return y<M-y?y:M-y};const set=new Set([0n,M/4n,M/2n]);for(let x=L;!set.has(x);x=F(x))set.add(x);
const p=[...set].sort((a,b)=>a<b?-1:a>b?1:0);let I=p.slice(1).map((x,i)=>[p[i],x]).filter(([a])=>a>=L);const E=I.map(([a,b])=>{let l=F(a),r=F(b);if(l>r)[l,r]=[r,l];return I.flatMap(([x,y],j)=>x>=l&&y<=r?[j]:[]);});let seen=new Set(),S=[];function reach(k){let A=new Set([k]);for(let x of A)for(let y of E[x])A.add(y);return A;}const reachs=I.map((_,j)=>reach(j));for(let i=0;i<I.length;i++)if(!seen.has(i)){const A=[...reachs[i]].filter(j=>reachs[j].has(i));A.forEach(j=>seen.add(j));if(A.length>1||E[i].includes(i)){if(!A.every(j=>E[j].filter(k=>A.includes(k)).length===1))throw Error("not simple");S.push(A.length)}}
S.sort((a,b)=>a-b);const want=Array.from({length:k-1},(_,j)=>2**j);if(String(S)!==String(want))throw Error(k+":"+S);return [k,I.length,S];
}
for(let k=2;k<=9;k++) console.log(audit(k));
```

## What transfers to other radices

In [Euclid's order-isomorphic low-radius sign-run subsystem](https://github.com/eliottcassidy2000/abstract-structures/commit/7e4ca17e9450ea792f9daac991fe62d21b464194), the smallest limiting magnitude is liminf of the run starts, while the largest limiting magnitude is limsup of the run ends. Consecutive start/end magnitudes satisfy end=(1−nextStart)/b. Therefore liminf D + b limsup D=2 for **that subsystem**, including all its aperiodic phases. The same isolation then holds within it in every radix; for example the fourth low-radius cycle has persistent disagreement 2(b^6−b^5+b^4−b^2+1)/(b^8+1). This is not a global ranking of persistent values in arbitrary radix, where higher-radius phases need not obey the sign-run hypothesis.

## High-strip isolation for even radix

[Gauss's high-strip tape conjugacy](https://github.com/eliottcassidy2000/math/commit/bd9e0992a8f368498ded87d0cb33ce5df41ba8dc) transfers eventual periodicity as well as the numerical order. Above the next high floor its binary tape eventually becomes one of the corresponding earlier periodic tapes; inverse contractions force the original folded orbit to enter the periodic orbit when that periodic tape starts. This proves the sharp isolation within the even-radix high strip. For the fourth high floor, the word LRRRLRLR uses inverse maps x ↦ (x+b−2)/b and x ↦ 1−x/b, in disagreement units. Their composition fixes (b^8−b^7−b^6+b^5−b^4+b^3+b²−b)/(b^8+1), the sharp cutoff below the third high floor. At b=2 this is 90/257. This formula is for the high strip, not the preceding low-code family.

## Archive ledger

- [The fixed-a affine period ladder](https://github.com/eliottcassidy2000/math/blob/99fa884df40285628c19c17a96cff09568f58d25/01-canon/theorems/THM-4058-exceptional-affine-triangle-period-and-simple-zero-monomial-ladder.md) distinguishes the first detecting cutoff from the existence of a period. Here it is likewise the *next* hole threshold that proves isolation of the preceding cycle.
- [Authenticated source fibres](https://github.com/eliottcassidy2000/math/blob/36eae186900685d75c1b21c78b041ee1a1fa74f0/05-knowledge/results/sixslot570_20261024/FIBRES.md) motivate keeping signed lifts separate from the folded observable. A folded itinerary by itself is not a signed phase.
- [Moving Gilbreath fronts](https://github.com/eliottcassidy2000/math/blob/36eae186900685d75c1b21c78b041ee1a1fa74f0/research/gilbreath-many-moving-fronts-dyadic-periods.md) distinguish a finite repeated itinerary from the infinite arithmetic wall. A candidate transfer would have to retain the source gaps, not just the folded signs.
