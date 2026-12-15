# The sharp gap cap for a delayed full-sign residue alias

[Littlewood's binary-spike construction](https://github.com/eliottcassidy2000/math/blob/4757dce1eb44884446489bf638bd779bab4864e0/research/gilbreath_full_sign_and_residue_alias_binary_tapes_20261215.md) gives two increasing tapes beginning 2,3 whose full signs (including ties) and residues agree modulo M=2m, while one first fails on any specified row ≥3. Its gap bound M+4 is **sharp** as long as all entries after 2 are odd. In fact the lower bound only needs the signs of adjacent gaps, not the whole board. This is an exact boundary on integer tapes, not a disproof of Gilbreath.

## Rigidity one gap level below the construction

Suppose both tapes have positive even gaps after the first gap 1, and these gaps are at most M+2. Matching input residues forces matching gap residues. Every residue has a unique allowed gap except residue 2 (mod M), whose two representatives are 2 and M+2. If one gap differs between the tapes it crosses this entire interval, and any adjacent equal gap in the other tape pair would have magnitude between its endpoints. Its comparison with the crossing changes sign or produces/destroys a tie, contradicting the observed signs.

Thus every neighbor of a changed gap must itself change. Furthermore they must change in the same direction: opposite crossings reverse the comparison. Induct along the even-gap tail. There are only two possibilities: the tapes are identical, or their entire even-gap tails are respectively constant 2 and constant M+2. In the second case the bad wall is already M+1 at row two and stays there. Since there is no even cap strictly between M+2 and M+4, the delayed binary-spike cap is exact. If the tapes share even their third entry, the constant ambiguity is excluded.

The missing information here is not unlimited computation or choice of sign. Below the sharp cap the residue fiber is a two-point crossing, and the **lowest** comparison strip already propagates rigidity. It is the first extra permissible even gap that lets a moved cell have a stationary neighbor on both sides. Compare the [Gilbreath borrow and address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/45f4efab7e21df0e959e0a4db9e267fc65db8c85/abstract-concepts/ternary-fold-joint-zero-pin-closure.md) and [marked wedge strategy example](https://github.com/eliottcassidy2000/abstract-structures/blob/0b2a6f44c1c7aa25ec2514765c40caca919ab1f1/abstract-concepts/frieze-wedge-unitary-crt-split-versus-strategy.md): even an otherwise lossy residue read can become exact when the local feasible fiber and its marked adjacency are kept together.

## A complementary one-terminal-prime census

Fix every earlier entry and vary only the last entry of a finite prefix. Its dependency is a single right boundary ray. For the actual values let d_j be the successive signed differences, ε_j=sign(d_j), and let s_0=1, s_j=ε_j s_(j−1) up to the first tie. On the branch preserving all signs, changing the last input by Δ changes each successive active comparison by s_(j−1)Δ. Thus each strict sign gives a half-line constraint, and the **first exact tie forces Δ=0**: before it, the coefficient is still ±1. If there is no tie, intersection of the half-lines is the exact admissible interval. It is unbounded upward only when every comparison was positive (the first negative comparison then imposes a finite upper end). This is the sign-aware version of the [one-variable terminal driver](https://github.com/eliottcassidy2000/math/blob/6e60fcc79ca0f48e400ec3dc854b03bcc6efd262/research/gilbreath_remote_spike_after_periodic_wheel_tail_20261214.md).

An exact replay on the first **16,384 primes through 180,503** found ties on every terminal ray except the three ending at 3, 5, 11. Those three are all forward. The other prefixes cannot have their last entry changed at all while retaining the full comparison signs, regardless of modulus. This explains the special vulnerability of the small [11→17 prime replacement](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_actual_wall_last_prime_mod4_chart_countermodel_20261214.md) without claiming that every later actual prime prefix has a tie. In particular it does not certify Gilbreath from the signs alone: the census used exact prime values to find the ties, and changing multiple entries is a different problem.

```js
const n=16384, bound=200000, seen=new Uint8Array(bound+1), P=[];
for(let x=2;x<=bound && P.length<n;x++) if(!seen[x]){
  P.push(x); for(let j=x*x;j<=bound;j+=x) seen[j]=1;
}
if(P.length!==n || P.at(-1)!==180503) throw Error('prime census');
const v=Int32Array.from(P), flag=new Uint8Array(n), free=[];
for(let row=1;row<n;row++){
  for(let e=n-1;e>=row;e--){
    const d=v[e]-v[e-1];
    if(!d) flag[e]|=1;
    if(d<0) flag[e]|=2;
    v[e]=Math.abs(d);
  }
  if(!(flag[row]&1)) free.push([P[row],flag[row]]);
  if(v[row]!==1) throw Error('wall fixture');
}
if(JSON.stringify(free)!=='[[3,0],[5,0],[11,0]]') throw Error('terminal rays');
```
The index e labels the fixed right endpoint of a dependency interval, so each flag is accumulated over precisely its terminal ray. The replay is finite and separate from the general sharp cap proof.
