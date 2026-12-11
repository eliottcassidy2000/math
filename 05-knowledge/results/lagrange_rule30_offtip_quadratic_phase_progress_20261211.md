# A mod-four information gate just behind the Rule 30 tip

Keep a forward (right-moving) characteristic and sum the first q values on it, with each bit complemented, to form D_q. This is the first off-tip difference after q steps for a flip one input to its left. Number initial bits x_0,x_1,x_2,… from the start of the characteristic rightward. The following statements hold for every fixed tail from x_3 onward:

| q | First bits relevant to D_q |
|---|---|
| odd | permutive in x_0 |
| q=2 mod 4 | independent of x_0; the mixed coefficient of x_1,x_2 is exactly one |
| q=0 mod 4 | independent of x_0; an affine function of x_1,x_2 |

In the middle phase the gate's conditional chance of 1 given a fixed tail is either 1/4 or 3/4 when x_1,x_2 are fair. With the tail known, revealing **either one bit gives no gain at all** over the optimal no-query accuracy of 3/4; revealing both gives certainty. This is a binary query statement about the conditional phase, not a claim about unconditional bias or the temporal dependence of the gates.

## Proof

Let U_s^j denote the bit on the fastest characteristic from x_j at time s. Then
```
U_(s+1)^j = U_s^j XOR (U_s^(j+1) OR U_s^(j+2)).
```
Every U_s^j is permutive in x_j and independent of smaller indices. Thus XORing the q complements of U_s^0 gives the claimed odd behavior and eliminates x_0 when q is even. For q=2m, group adjacent times s=2r,2r+1. The even-length parity telescopes by pairs:
```
D_(2m) = XOR_(r=0 to m−1) [U_(2r)^1 OR U_(2r)^2].
```
Differentiate in x_1. The first argument of each OR toggles, the second is unaffected, so the derivative is the XOR of the m terms 1 XOR U_(2r)^2. Differentiating that expression in x_2 gives m mod 2, independently of the tail. For fixed tail the restriction to x_1,x_2, in binary algebraic normal form, is therefore
```
a XOR b x_1 XOR c x_2 XOR (m mod 2) x_1 x_2.
```
A two-bit Boolean function with a nonzero mixed coefficient has an odd number of ones: precisely one exceptional corner and three copies of the opposite output. A single coordinate query leaves one row (or column) constant and the other tied, giving accuracy (1+1/2)/2=3/4. The query can be chosen after inspecting the tail, and randomization cannot improve either choice. At q divisible by four the table is affine and can be constant, a dictator up to complement, or XOR up to complement. Already at q=4 the witness tails in the replay give all three types.

The D_q notation here corresponds to D_t of the [pulse edit](lagrange_rule30_two_tick_pulse_edit_20261211.md) with q=t+2 and x_0 at spatial position −t. That paper uses the odd case to randomize the gate with the preceding pivot. In contrast the even q=2 mod 4 case locates a two-pivot obstruction to reading the gate from only part of the relevant boundary. This does not bound how often a run-capping policy arrives at a favorable state: [the hard-cap calculation](https://github.com/eliottcassidy2000/math/commit/51fdc08f29e861b941845fd71ff58a33350d984f) depends on the joint distribution of gate and current run, not just the standalone gate.

## Exact replay

Across q=2,…,10 there are 87,381 fixed-tail tables. At q=6, e.g., 76 tables have one 1 and 180 have three; the exact 3/4 optimal conditional query result is independent of this imbalance. For q=4, with x_3 least significant in the tail integer, tails 0, 2, and 7 realize a constant, a dictator up to complement, and XOR up to complement respectively.
```javascript
function parity(q,z){let a=0;for(let i=0;i<q;i++){a^=1^(z&1);z=z^((z>>>1)|(z>>>2));}return a;}
let checks=0,types={};
for(let q=2;q<=10;q++){
  const width=2*q-1,tally={};
  for(let tail=0;tail<(1<<(width-3));tail++){
    const x=tail<<3;
    const z=[0,1,2,3].map(i=>parity(q,x|(i<<1)));
    for(let i=0;i<4;i++)if((parity(q,x|(i<<1)|1)^z[i])!==(q%2))throw Error("tip");
    if(q%2===0){
      if((z[0]^z[1]^z[2]^z[3])!==((q/2)%2))throw Error("mixed");
      const w=z.reduce((a,b)=>a+b,0);tally[w]=(tally[w]??0)+1;
    }
    checks++;
  }
  if(q%2===0)types[q]=tally;
}
console.log({checks,types});
```

## Archive transfers

* The [signed Bose cutoff](https://github.com/eliottcassidy2000/math/commit/729d18b563e3dc4d8633b9fd02ffd9de6612f39f) separates formal digit identities from accidents in a particular finite-field chart. Here the mixed derivative is a formal all-tail identity, while the linear coefficients genuinely depend on the chart.
* The [grouped CRT nerve](https://github.com/eliottcassidy2000/math/commit/a54cf4152ed639a0786792edbf82850fd76e0d15) motivated looking for information invisible to individual tests but forced by a pair. This gate gives an exact predictive version, not a congruence representation of Rule 30.
* The [four-vertex endpoint reversal](https://github.com/eliottcassidy2000/math/commit/71f38e8baa3db4d815b395c2c10accfaa41124a3) also separates one unresolved bit from a marked joint state; its graph-query theorem concerns the local tile, whereas this result concerns a character extending through q rows.
