# Exact all-order omission heights on any fixed wheel, with a local startup exception

Given any odd wheel modulus W >= 3 and any k >= 1, there is a finite odd integer tape whose points are all congruent to +1 or -1 modulo W, with gaps in {4W-2, 4W, 4W+2}. Mark k consecutive optional points and retain the terminal point. Every proper omission pattern has normalized bottom exactly zero at every new exit; the full omission gives height exactly 2. This is not obtained by scaling a height-two tape. It preserves the exact height while growing the gap cap.

The old **local** tape has binary normalized bottoms after its first gap; that first bottom is larger than 1. There is no claim of a splice into the actual prime prefix, arbitrary-wheel admissibility of one fixed tape, or consecutive-prime realization. This is a fixed-wheel version of [Cauchy's exact AND table](https://github.com/eliottcassidy2000/math/blob/d399c07eb339fa43ab1fb2ef5c08e713c2a56011/research/cauchy-gilbreath-symmetric-all-order-omission-and-zero-parity.md), using the isolated sign choices in [his wheel-three construction](https://github.com/eliottcassidy2000/math/blob/90e202936185aaf8f94df80adfa01659e0f866a1/research/cauchy-gilbreath-unbounded-omission-order-survives-wheel-three.md), with a different even baseline. [Cauchy's separate fixed-wheel ramp](https://github.com/eliottcassidy2000/math/blob/7480cbdf0bf12c6cf753d098c3aa130fbc8fbdd8/research/cauchy-gilbreath-unbounded-order-any-fixed-prime-wheel.md) has a safe startup and a smaller gap cap, but asks only for binary proper exits. The additional requirement here is that every proper exit is exactly zero.

## Exact integer and parity construction

Work in half-gaps. Set B=2W and b=kB-2, and choose a power of two M with M-1 >= (kB-2)k+1. Put m=(b+1)M. Prescribe the old right edge E[0]=B, E[jM-1]=1 for j=1,...,b, and zero elsewhere. The inverse binomial transform over F2 places all odd raw half-gaps at positions (q+1)M-1 from the newest end: Lucas splits off the low bits, and all those bits must be set. For an odd slot choose B+1, B-1, B+1, ... in chronological order. At other slots use B. Starting at the positive odd point 2W-1 in residue -1, the odd slots change the full-point residue alternately by +2 and -2, and all other slots hold it. Odd slots are isolated, so the first difference row is binary. Every edge entry after the first is therefore the actual binary value given by the binomial transform, not just a parity proxy. The newest half-gap is B.

Append k+1 half-gaps B. Omissions merge them into a positive composition of (k+1)B. The full merge subtracts B and b unit drivers, leaving 2. In a proper composition its first part is x=jB with 1 <= j <= k. After the initial driver B the height is even, at most (k-1)B. If positive, there is a plateau of M-1 consecutive ones in its right edge once it first reaches 1, after at most (k-1)B-1 unit drivers. If zero, the very first unit driver sends it to 1, with the same plateau. After this the edge is binary. At most k later lanes remain, each bounded by kB. The [shared binary-reserve lemma](https://github.com/eliottcassidy2000/math/blob/bda5b795780084f20e66e0c79316de1bf2ba3eab/research/gilbreath-linear-binary-reserve-sharp-dyadic-and-cap-three.md) applies to that plateau: (kB-2)k+1 ones suffice on the same scan word. Hence all proper exits are binary.

All merged inputs are even. Modulo two, after r new inputs the bottom is the coefficient of X^(m-1) in E(X)/(1+X)^r. The head coefficient B vanishes. At every marked tap jM-1 the contributing binomial is C((b+1-j)M+r-1,r-1), odd by Lucas because r-1 <= k < M. There are b even-many taps, so every bottom has parity zero. Together these steps give the exact height function 2 AND, rather than merely a bound or a parity obstruction.

## Two low-cap obstructions, independent of the old anchor

If all these new exits have even parity, look just at each possible first exit: retain each marked point in turn as the first point, or merge to the terminal point. For a single append x its parity is x+sum(E) mod 2, so those k+1 points are in one class modulo 4. This uses only the one-exit slice of the omission tensor, not recovery of the full parity table. In particular all k gaps *between these k+1 points* are multiples of 4 (the bridge from the old anchor to the first point need not be).

* With gap cap 6 and all k+1 points coprime to 3, k <= 1. Two successive gaps would both be 4 and hit all three residues.
* With gap cap 8 and all k+1 points coprime to 15, k <= 5. The internal gaps must alternate 4,8: repeating either hits all three residues. Starting with 4, the first six offsets modulo 5 are 0,4,2,1,4,3, covering all residues. Starting with 8, the first seven are 0,3,2,0,4,2,1. Six points are possible for the wheel constraint alone: start at 19 and use gaps 8,4,8,4,8. This shows sharpness of the residue-only bound, not existence of a height witness at k=5.

Thus the gap-8 wheel-three construction need not and, after adding the wheel at 5 for k>=6, **cannot** keep an identically zero new-exit transcript. This does not obstruct proper exits of height 1 or a nonconsecutive optional subset.

## Replay

Tested all proper masks at orders 1–4 for W=3, 1–3 for W=15, and 1–2 for W=105. The subset transform replays the exact old edge because a direct check first proves the entire first-difference row is binary.

```js
function app(E,x){const A=[x];for(const y of E)A.push(x=Math.abs(x-y));return A}
function check(W,k){
 const B=2*W,b=k*B-2;let M=1;
 while(M<=(k*B-2)*k+2)M*=2;
 let m=(b+1)*M, E=Array(m).fill(0), raw=Array(m).fill(B), sign=1;E[0]=B;
 for(let j=1;j<=b;j++)E[j*M-1]=1;
 for(let q=b;q>=0;q--){
  let a=0;for(let j=0;j<b;j++)a^=Number((q&j)===j);
  if(a){raw[m-(q+1)*M]=B+sign;sign=-sign;}
 }
 let p=-1;
 for(let i=0;i<m;i++){
  p+=2*raw[i];const r=((p%W)+W)%W;
  if(r!==1&&r!==W-1)throw Error("wheel");
  if(i&&Math.abs(raw[i]-raw[i-1])>1)throw Error("nonbinary old first-difference row");
 }
 let A=raw.slice().reverse().map(x=>x%2);
 for(let d=1;d<m;d*=2)for(let i=0;i<m;i++)if(i&d)A[i]^=A[i-d];
 A[0]=raw.at(-1);
 if(String(E)!==String(A))throw Error("anchor");
 if(app(A,(k+1)*B).at(-1)!==2)throw Error("full");
 let count=0;
 function f(A,r){if(!r){count++;return}for(let j=1;j<=Math.min(k,r);j++){let D=app(A,j*B);if(D.at(-1)!==0)throw Error("proper");f(D,r-j);}}
 f(A,k+1);
 return {W,k,m,count};
}
console.log([[3,1],[3,2],[3,3],[3,4],[15,1],[15,2],[15,3],[105,1],[105,2]].map(([a,b])=>check(a,b)));
```
