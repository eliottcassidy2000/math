# Two low phases give sharp six- and three-clock vetoes at landing four

The [three length-76 terminal tapes and their optimal seven-prime bank](https://github.com/eliottcassidy2000/math/blob/e7398f1c57b56410ccda2b02295438e894180a14/research/collatz-length76-three-terminal-tapes-sharp-seven-prime-bank.md) have a smaller certificate when the phase is available. The eight arithmetic base rows for each tape split into four with exponent 13 mod 24 and four with exponent 16 mod 24. A *phase-specific shared bank* must reject every one of the four base classes on each of the three tapes. Among primes 5 through 83 its sharp size is **six at phase 13 and three at phase 16**, both at field precision and with one lift at every prime. This is not a six-prime unconditional bank: phase 13 and phase 16 use different banks, and the seven-prime result for a single bank testing both remains unchanged. No extension of the reverse-depth cutoff follows.

## The field bank has real cycles before the phase is fixed

For the fixed field bank (13,29,43,59,71,79,83), the safe clocks given by first return of the signed pair are (7,14,21,15,35,40,7). The scopes containing the 3-, 5- and 7-digits pairwise intersect as subtrees in any putative join tree (through clocks 15, 21 and 35). Three pairwise intersecting subtrees of a tree meet at one node, but no clock observes all three digits. Thus an unconditional join tree does not exist for these scopes. This does not mean the published acceptance masks require a cyclic computation.

After conditioning on the base, the 2- and 3-parts of every tested clock are pinned. In the field bank only the 5- and 7-digits are shared freely. The lifted bank (7,13,29,59,71,79,83) has safe clocks (28,91,406,885,2485,3160,581). The new 7-digit in the read at 7 can be shared, but the other added lift digits are private to their respective reads. After imposing the base, in both banks the only row depending on both free digits is the one at 71. Hence all projected rows combine into a mask on just 35 CRT addresses. It is a star join, not a triangle. The underlying move is the [divide out a marked prime core](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) principle, used here for exact finite compatibility, not Haar measure.

Precisely, for a fixed arithmetic row e=r mod m, retain only local residues e_i=r mod gcd(m,d_i) in the mask at clock d_i. Project each mask onto its freely shared digits. Conversely any shared address passing these projected masks lets one restore a local row independently at each read: no pair can conflict on an omitted private digit or on a digit pinned by m. Generalized CRT then combines all chosen rows and the base. In particular projecting before imposing the base, or identifying the two low phases, is not valid.

Some inclusion-minimal field vetoes within the fixed seven-prime bank, listed by tape and phase:

| tape | e=13 mod 24 | e=16 mod 24 |
|---|---|---|
| 1 | 13,29,43 | 13,29,83 |
| 2 | 13,59,71,79,83 | 13,29 |
| 3 | 13,29,83 | 13,29,83 |

For the second tape at phase 13, the coupling is substantive. The 5-shore shrinks to {0} and the 7-shore to {0}, but the 71-mask forbids the common address 0 mod 35. Both projections of that mask contain 0 (for example it contains 10 and 7); projecting away their correlation would fail to reject. At phase 16 it instead has a two-read veto on the 7-address. This is the same structural distinction as keeping named partners rather than shore counts in a pairing clock, not a numerical equality of the two models.

## Exact search and reproducibility

For each lifted or field clock, enumerate all residues by the integer update (u,v) -> (5u+12v,2u+5v), starting at (1,1); use the signed return d modulo p and the safe period pd modulo p squared. Apply the cleared square flag and the exact base class before projecting. The following output lists precision power, phase, optimal size, number of optimal banks and one such bank:

```
1  13  6  5  13,31,59,71,79,83
1  16  3  1  13,29,83
2  13  6  7  7,13,59,71,79,83
2  16  3  1  13,29,83
```

Use the JS in the pinned seven-prime source, replacing its last loop (beginning with `for(const power of [1,2])`) with the following. Its `feasible` projects private digits out and tests all remaining choices with shared-gcd congruences. Since local tests are monotone in the selected primes, the exhaustive subset search proves sharpness within the given bank and precision.

```js
for (const power of [1,2]) for (const phase of [13,16]) {
  const bank=bs.filter(x=>x[0]<=83), ps=bank.map(x=>x[0]);
  const W=ts.map(t=>{
    const [F,A,B,ph]=v_classes(t), rowsByKey=new Map();
    const base=getJoint(ph).filter(([r,m])=>m%24n===0n&&r%24n===BigInt(phase));
    if(base.length!==4) throw Error("base count");
    for(const [r,m] of base){
      const rows=bank.map(([p,_,d])=>{
        const q=p**power; d*=p**(power-1);
        const g=Number(v_gcd(m,BigInt(d))), e=Number(r%BigInt(g));
        const a=Number(v_mod(F*A,BigInt(q))), b=Number(v_mod(F*B,BigInt(q)));
        const squares=new Uint8Array(q), mask=[];
        for(let i=0;i<q;i++) squares[i*i%q]=1;
        for(let j=0,u=1,v=1;j<d;j++){
          if(j%g===e && squares[(a*v*v+b)%q]) mask.push(j);
          [u,v]=[(5*u+12*v)%q,(2*u+5*v)%q];
        }
        return [p,d,mask];
      });
      rowsByKey.set(JSON.stringify(rows),rows);
    }
    return [...rowsByKey.values()];
  });
  for(let n=1;n<=7;n++){
    const S=[], solutions=[];
    function walk(i){
      if(S.length===n){
        if(W.every(B=>B.every(rows=>!feasible(S.map(j=>rows[j])))))
          solutions.push(S.map(j=>ps[j]));
        return;
      }
      for(let k=i;k<=ps.length-(n-S.length);k++){
        S.push(k); walk(k+1); S.pop();
      }
    }
    walk(0);
    if(solutions.length){console.log(power,phase,n,solutions);break;}
  }
}
```
