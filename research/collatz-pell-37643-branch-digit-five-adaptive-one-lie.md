# One lie on unshifted Pell reads: five adaptive versus six fixed for branch and digit

Continue the actual sharp length-32 shared-square Collatz joins. On the critical 41 / central 523 blind cell, keep the coarse anchors (including 37643) fixed and recover **the branch and the first fine 37643 digit**. A query is one raw residue of the same seed modulo a chosen prime power, each prime at most once, prime ceiling 3162011. The fine target digit may not be read directly at 37643. At most one full reply is false. The exact worst-case budget is **five adaptive versus six fixed**. The fixed result is [Ramanujan's](https://github.com/eliottcassidy2000/math/blob/1e81b1d82decbbedce5317df5a81bfaa4452a8c9/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md#recovering-both-branch-and-digit-under-one-wrong-report); the new part is the feedback upper bound and the four-query adaptive lower bound at arbitrary finite precision.

## Five queries

Call the four digit-active primes A=225859, V=752861, C=2032721, and D=3162011. Read V and 5 first, at precision one. Both give a branch label (the V images of the two branches are disjoint). If their branch labels agree, that label is correct. Read A,C,D; the four digit reads together correct one error because distinct digit phases can agree on at most one of A,V,C and never agree on D. Once the branch is known, its digit is an invertible affine function of the phase e mod 37643 on the marked coarse cell. If the branch labels disagree, the single error is already spent: read 7 and D for the true branch and digit using four reads total. If either reply is outside the allowed branch images it is already known to be the error; the other reply gives the branch, and D reads the digit. This uses distinct observed primes and no sign or shifted read.

## Four queries are insufficient

First restrict to a **common transverse phase**, choosing e≡2 mod 5 and e≡13 mod 27. Then choose the midpoint of each lifted reflection in its own auxiliary prime-power phase. This retains every j=e mod 37643 on each branch. More explicitly, the signed periods of A,V,C are, at precision one, q,10q,27q with q=37643. Their centers are 30179,204744,427166, so the displayed small phases satisfy the center-sum conditions on 5 and 27. The factor 2 in V requires only that both exponents have the same parity. At precision a the reflection lifts and the period is multiplied by the odd factor p^(a−1); choose the transverse e class to be half of its lifted center there. The returns at the three primes have nonzero off-diagonal coefficients after dividing by their prime (8649, 687708, 105685 up to the common signed normalization), so the lift is unique by the usual norm-one group induction. These factors and the choices mod 5 and 27 are compatible with the original branch and marked coarse anchors. The odd signed period 21q at D and its extensions can have their non-q parts fixed jointly on both branches. Each other prime has no q factor in its exponent period and gives only a constant on each branch after all transverse classes are frozen. The same coarse target address at 37643 is fixed by hypothesis. A finite decision tree uses only finitely many precisions, so CRT makes this simultaneous, with arbitrarily large genuine witnesses for each state (b,j). The [all-precision one-lie midpoint argument](https://github.com/eliottcassidy2000/math/blob/8acdf746003cd9068edd3530de8c79f63298e823/research/collatz-pell-one-lie-sharp-ceiling-at-all-raw-precisions.md) uses the same idea for a fixed branch, but here all three folded clocks are frozen at once.

Give the decoder this phase information for free. Its queries are at most as powerful as these ideal ones:
- A and C are branch-blind reflections of j with distinct centers, hence both identify (even,j) and (odd,j).
- V is a branch bit plus a reflection of j with a third center.
- D gives j alone.
- Every other query is at most a branch bit, which we can allow without limit.

Two simple adversary facts: two distinct candidates with no spent lie cannot be distinguished by two remaining queries (answer once for each). One candidate with no spent lie and one with a spent lie cannot be distinguished by one remaining query (answer for the latter). Consequently with two queries left, the first of them has to separate the zero-lie candidate from *every* still-live one-lie candidate.

Now inspect the first query.

1. **A or C.** Choose an answer with two reflected digits and both branches, so four candidates with no spent lie. The second query must separate all four, or two survive with no spent lie and two queries left. Only V can separate them. Answer V truthfully for one candidate. Among the remaining one-lie candidates are its opposite-branch copy and its same-branch partner from the original fold. No unused query separates it from both.
2. **V.** Choose a non-singleton same-branch pair, both with no spent lie. The second query must separate the pair, so it is branch-blind. Answer truthfully for one of them. Its same-branch fold partner and its opposite-branch copy are both live with one spent lie. Again no unused query separates it from both.
3. **D.** Choose a digit not fixed by any fold. The second query must separate its two branches, so it is either V or a branch bit. Answer truthfully. The opposite-branch copy has one spent lie. If the second read was V, the same-branch V partner is also live with one spent lie, and no remaining query separates both. If the second read was a branch bit, *all* other digits on the chosen branch have one spent lie. V still shares the selected digit's reply with its same-branch partner, and every other available read misses either that partner or the opposite-branch copy.
4. **Branch bit.** Answer truthfully on one branch. Even if the branch is now given for free, three reads cannot correct a lie about j: if the first digit read folds, answer at a doubleton and use the two-query obstruction. If it is D, choose a digit not fixed by any fold. Any proposed second read leaves one reflected partner of the genuine digit with a spent lie, and the final read cannot resolve that pair. Hiding the fact that the initial branch report was truthful cannot help.

Thus four fail. The argument concerns the target pair, not reconstruction of the exact large seed; the Pell phase identifies the fine digit once the branch is known. The abstract replay below checks small odd boards independently of the arithmetic transport; the combinatorial proof is uniform and applies to the actual q.

## Small-board replay

```js

function solve(q, fixed){
 const ks=[1,2,3,4,5,6], n=2*q, all=(1n<<BigInt(n))-1n, mm=x=>(x%q+q)%q;
 const fold=(z,c)=>Math.min(z,mm(c-z));
 const boards=[(b,j)=>fold(j,0),(b,j)=>b*q+fold(j,1),(b,j)=>fold(j,2),(b,j)=>j,(b,j)=>b,(b,j)=>b].map(f=>{
   let t=new Map;for(let x=0;x<n;x++){let k=f(Math.floor(x/q),x%q);t.set(k,(t.get(k)||0n)|(1n<<BigInt(x)));}return [...t.values(),0n];
 });
 const few=x=>x===0n||(x&(x-1n))===0n, memo=new Map();
 function win(d,used,a,b){
   if(few(a|b))return true;if(!d)return false;
   const s=[d,used,a,b].join(",");if(memo.has(s))return memo.get(s);
   let ok=false;
   for(let i=0;i<6&&!ok;i++)if(!(used&(1<<i))){
     ok=boards[i].every(m=>win(d-1,used|(1<<i),a&m,(b&m)|(a&(all^m))));
   }memo.set(s,ok);return ok;
 }
 if(!fixed)return [win(4,0,all,0n),win(5,0,all,0n)];
 return win(3,0,(1n<<BigInt(q))-1n,0n);
}
for(let q of [5,7,11,17])if(solve(q,false).join()!=="false,true"||solve(q,true))throw Error("query proof replay");

```

Lateral archive reads: [nested Zsigmondy wheel sufficiency](https://github.com/eliottcassidy2000/math/blob/3539936934fd9ebe30e6ffb0b97ee2748d219878), [near-sink Z7 cone port constraints](https://github.com/eliottcassidy2000/math/blob/27b58fb4e15aa0c687bc15bd73024ec511233a3f), [honeycomb doubling rows and history-blind port failure](https://github.com/eliottcassidy2000/math/blob/4c466ee2c0cf8f6d20b7cabdd097057c4e242ceb). The transferable distinction is what can be fixed in a transverse fiber before responding adaptively: a branch label, a parent port, and a full decision transcript are different reads.
