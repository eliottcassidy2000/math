# Gilbreath: periodic wheel tails can force bounded prefixes to become binary

**Proved for fixed tails and arbitrary finite prefixes; not a prime-sequence contraction result.** [Hardy's strip census](https://github.com/eliottcassidy2000/math/blob/58ba94b371b0551c164fb3b8d561a4bbc92e0b74/05-knowledge/results/hardy_gilbreath_boundary_control_and_modular_limit_20261212.md) chooses a small control word for a bounded strip. [Weil's Fermat wheel](https://github.com/eliottcassidy2000/math/blob/ceac853af3d7ba53f030d78dcd24aeafc7d51e55/research/gilbreath-five-fermat-wheel-isolated-deletion.md) gives a periodic binary tail that eventually vanishes. In contrast a nonnilpotent binary wheel tail automatically controls any bounded prefix, with no tuning of the driving word. The difference is read from a cyclic binary matrix, not from the largest gap alone.

## A forced strip theorem

Consider F mutable columns with entries in [0,M], M≥1 integer, each updated by absolute difference with its right neighbor. Supply a binary sequence u(t) to their right. Suppose u has no run of R+1 zeros. Then all F columns become binary in at most
```
(M−1)[F(R+1) + F(F−1)/2]
```
updates, and stay binary. If u merely has infinitely many ones, eventual contraction still holds without the displayed time guarantee.

Write p_i(t) for the parity in a column and E for forward time shift. The exact identity is p_(i+1)=(I+E)p_i. Thus p_(i+d)=(I+E)^d p_i. A run of L≥d zeros in p_i imposes L−d zeros on p_(i+d); in particular at distance d to the driving boundary the longest all-zero parity run is at most R+d. The d term is sharp, by initializing all d columns at zero and giving the boundary its first one only at time R. Also if p_i is eventually zero then every parity to the right is eventually zero; this gives the qualitative assertion for infinitely many ones.

Once a column to the right is binary, the next entry to its left stays unchanged on a driving zero and drops by one on a driving one until it reaches {0,1}, where it stays. Start with the rightmost mutable column, then work left. For the kth mutable column counted from the right, the binary drive comes from distance k−1 to the external boundary and supplies a one in every R+k time positions. At most M−1 ones are needed. Sum the time bounds. This concerns entry into the binary box, not necessarily early-time safety of an attached odd Gilbreath edge.

## Which cyclic binary waves are inexhaustible?

For a periodic row with L=2^s m sites, m odd, let S be cyclic spatial shift, D=I+S, and v the parity word at any fixed initial time. The nilpotent sector for D is exactly
```
ker D^(2^s) = ker(I+S^(2^s)).
```
Indeed X^L−1=(X^m−1)^(2^s), X^m−1 has a simple root 1 in characteristic two, and therefore the maximum nilpotent chain at that root has length 2^s. Said differently, v dies iff it already repeats with spatial period dividing 2^s. This criterion can be computed on the arithmetic half-gaps without running the integer rule first.

If the periodic integer tail becomes binary at time τ and its parity word is not in that sector, then at every phase its time trace has bounded zero runs. After 2^s steps the surviving vector lies in the invertible sector. Let Q(X) be its minimal annihilator for D on that vector and d=deg Q. Q has nonzero constant term. It is also the exact minimal recurrence at **each individual spatial port**: if a polynomial P annihilates all future outputs at one port, then all evaluations of S^j P(D)v there vanish since S^j=(I+D)^j; these sample the whole board. Hence P(D)v=0. A run of d zeros after the transient would force all future outputs at that port to vanish, which is impossible. Set R=d−1 in the strip bound, from time max(τ,2^s). The dimension d is at most L−2^s, even if the time trace period is much larger. For a cyclic trace, the exact finite period is the same at every port, by the same annihilator argument.

This also gives a converse at the level of arbitrary bounded prefixes: if a binary tail is nilpotent, its temporal driving stream has only K ones at the selected port. A single initial column with value K+2 stays nonbinary for ever. The converse allows arbitrary M and does not say that a particular small prefix fails.

## Exact modular examples

For an odd prime q alone, the odd wheel has L=q−1 half-gaps, all 1 except one 2 at the deleted q. Its parity row has one unique zero and hence least period L. It becomes binary in a single step. Thus whenever q−1 is not a power of two, **any finite bounded prefix of integer half-gaps followed by this q-wheel eventually becomes binary**. For q−1 a power of two the tail dies and cannot guarantee contraction for arbitrary bounded prefixes. This isolates a distinction between the Fermat and non-Fermat rows that the gap bound of 2 cannot see. On a composite wheel the same test applies after verifying integer binary entry. Examples W=21, 35, 105 have lengths 12, 24, 48; integer binary entry occurs at rows 2, 4, 14 and the parity word does not have period dividing 4, 8, 16 respectively.

This proves eventual control for a periodic arithmetic surrogate, not for consecutive primes. Deleting infinitely many wheel candidates, or switching to denser wheels along the tail, need not preserve the driving nonzero parity stream. It also does not prove that a finite prime prefix attached to the wheel had a safe leading edge *before* binary entry. [Lagrange's fixed-wheel obstruction](https://github.com/eliottcassidy2000/math/commit/a8ea41fc4b829bf2cb932baec9772a600b9067cc) illustrates the loss when ignoring those deletions. The next test is to retain a controlled zero-gap bound for the temporal drive after specified deletion runs, rather than infer it from modular membership alone.

## Exact replay

Check all 2046 parity words of periods 1 through 10, 7008 phase/time contraction experiments with a width-four bounded prefix, and 260 sharp initial-silence controls.
```js

let bins=0,forced=0,sharp=0;
for(let m=1;m<=10;m++){
 let d=1;while(m%(2*d)===0)d*=2;
 for(let mask=0;mask<2**m;mask++){
  const a=Array.from({length:m},(_,i)=>mask>>i&1);
  const expected=a.every((v,i)=>v===a[(i+d)%m]);
  let y=a.slice();
  for(let t=0;t<d;t++)y=y.map((v,i)=>v^y[(i+1)%m]);
  if(expected!==y.every(v=>!v))throw Error("nilpotence");bins++;
  if(expected)continue;
  // Every nonzero boundary phase hits in each m consecutive time positions.
  for(let t=0;t<4;t++){
   const flags=Array(m).fill(0);let z=y;
   for(let k=0;k<m;k++){for(let j=0;j<m;j++)flags[j]|=z[j];z=z.map((v,i)=>v^z[(i+1)%m]);}
   if(flags.some(v=>!v))throw Error("phase silent");
   let row=[3,2,3,3],drive=y;
   const B=8*m+12;
   for(let k=0;k<B;k++){
    row=row.map((x,i)=>Math.abs(x-(row[i+1]??drive[0])));
    drive=drive.map((x,i)=>x^drive[(i+1)%m]);
   }
   if(row.some(v=>v>1))throw Error([m,mask,row]);forced++;
   y=y.map((v,i)=>v^y[(i+1)%m]);
  }
 }
}
for(let F=1;F<=20;F++)for(let R=0;R<=12;R++){let x=Array(F).fill(0);
 for(let t=0;t<R+F;t++){if(x[0]!==0)throw Error("early");x=x.map((v,i)=>v^(x[i+1]??+(t%(R+1)===R)));}
 if(x[0]!==1)throw Error("late");sharp++;
}
return {bins,forced,sharp};
```
