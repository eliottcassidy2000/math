# Prime 7 breaks the equal-stride depth-two theorem, even with exact hot outputs

At prime 5 the [ten-value phase census](https://github.com/eliottcassidy2000/math/blob/e649baebc7e4edd880c004ca224e4299cc7de390/research/gilbreath-depth-two-ten-value-prime-five-wheel-equal-stride.md) allowed nonperiodic switching, but every return at a common fork had the same total stride. At prime 7 the corresponding statement fails. This time even the **integer** depth-two output can stay constant throughout arbitrary switches.

Use low half-gaps L={1,2,3,4,5,6,7}, high half-gaps H={29,30,31,32,33,34,35}. Each band has a unique representative of every residue mod 7, the largest internal width is 6, and the band separation exceeds twice that width. Work at state (4,33;1), meaning those two retained gaps and starting prime residue 1 mod 7. The following two appended words are legal first returns:
```
A = 32,3,2,31,32,3,4,33
B = 34,5,6,35,34,5,6,35,34,5,4,33,32,3,4,33
```
At every covered triple the depth-two absolute-difference output is **28**. All covered checkpoint residues are nonzero mod 7. The words end in the same pair (4,33) and return to the same starting residue. There is no intermediate return to the marked state in either word. The physical displacement after A is 280 for 8 steps, and after B it is 616 for 16 steps. In particular A A and B have the same length and different physical displacements **560 and 616**.

The two loop checks only involve the named input pair followed by the appended word. The final two gaps of a loop become the initial pair for the next loop, so there are no unverified cross-loop triples. A direct replay is:
```js
const A=[32,3,2,31,32,3,4,33];
const B=[34,5,6,35,34,5,6,35,34,5,4,33,32,3,4,33];
for(const [w,span] of [[A,280],[B,616]]){
 const V=[4,33,...w], R=[1];
 for(const v of V)R.push((R.at(-1)+2*v)%7);
 if(R.includes(0)||R[w.length]!==1||V.at(-2)!==4||V.at(-1)!==33||
    2*w.reduce((a,b)=>a+b,0)!==span)throw Error('return');
 for(let i=0;i<w.length;i++){
  if(Math.abs(Math.abs(V[i]-V[i+1])-Math.abs(V[i+1]-V[i+2]))!==28)
   throw Error('depth two');
  if(i>0&&R[i]===1&&V[i]===4&&V[i+1]===33)throw Error('early return');
 }
}
```

## What the obstruction rules out

- The common state does not determine cumulative motion or a unique mean stride. Take N copies of A A then N copies of B. At the 16-step checkpoints, for any real mean stride at least one half has errors changing strictly from one step to the next relative to its nominal floor: the two slopes differ by 56, so one is at distance >=28 from the fitted slope. Therefore at least N+1 distinct cumulative offsets are needed.
- This obstruction can be made invisible to **any prescribed finite wheel** by changing the scale: multiply every gap by a common factor divisible by all other wheel primes and congruent to 1 modulo 7, and choose the starting residue 1 at those primes. Every endpoint then stays nonzero there, while the mod-7 checks and exact equality of hot outputs persist. The band widths are allowed to grow with the wheel. This is not a fixed-band result for all wheels at once.
- These are synthetic wheel traces, not actual consecutive-prime lists or a counterexample to a logarithmic prime-run bound that uses more than the stated marks. They identify the limit of extending the *equal-return-stride* method from prime 5 to prime 7.
