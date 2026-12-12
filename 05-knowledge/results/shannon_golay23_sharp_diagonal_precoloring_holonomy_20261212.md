# Sharp conditional diagonal extension on the four Golay holonomies

2026-12-12. [Hadamard's theorem](https://github.com/eliottcassidy2000/math/commit/2eda8557a910fa43e51b730e6ac81e5d973ab022) extends any assignment to the 23 diagonal bits of [Euclid's torus](https://github.com/eliottcassidy2000/math/commit/08a5bd672d4bb70f80801656dc23ce8a1e7629b8). Here is the exact worst case and best case for each holonomy. The table counts named colors, and its last column includes all 2^23 assignments to those prescribed bits.

| Holonomy | Minimum | Prescriptions attaining min | Maximum | Prescriptions attaining max | Sum |
|---|---:|---:|---:|---:|---:|
| 00 | 4,455 | 46 | 4,106,118,243 | 2 | 1,093,670,905,996,102 |
| 01 | 68,706 | 46 | 1,885,315,396 | 46 | 1,089,801,717,682,688 |
| 10 | 51,626 | 46 | 2,350,619,716 | 46 | 1,091,227,237,994,688 |
| 11 | 2 | 2 | 1,328,233,534 | 46 | 1,091,996,021,458,688 |

Thus in the genuine global-color sector each prescription has at least 4,455 extensions, whereas the twice-twisted sector has a prescription with only two, even though its overall number of extensions is comparable.

## Transfer along the complementary 46-cycle

Follow A_x → B_(x+1) → A_(x+5) for x=5i mod 23. At each vertex the fixed diagonal bit forbids exactly one pair of stored inputs (incoming a, outgoing b). The transfer matrix is J−E_ab, with rows indicating incoming bits and columns outgoing bits. At A_x the forbidden pair is (d_x,d_x). At B_y, y=x+1 mod 23, it is
```
(d_y XOR u·[y=0], d_y XOR v XOR u·[y≥19]).
```
These offsets come from the same two deck shifts as in Euclid's total count. The conditional extension count is the trace of the ordered 46-fold product, by summing over the initial bit and requiring it back at the end. Complementing all diagonal bits conjugates all transfers simultaneously by the swap, and leaves the trace fixed.

In the untwisted case, remove the forced swap part of each transfer as in Hadamard's proof. In cycle coordinates m_i=d_(5i), the correction word reads (m_i,1−m_(i+14)) for i=0,…,22, with the indices modulo 23. Each zero contributes I+E_01 and each one contributes I+E_10 (or vice versa under a common complement). The trace is invariant under rotation of the m_i and under complement. A separate 182,362-orbit evaluation using these two shears returned the same extrema: the minimum is the orbit of eleven consecutive 1s in cycle coordinates, the maximum is the two constant prescriptions, and the next distinct trace above the minimum is 5,538. At the maximum the correction word alternates and the trace is the Lucas number L_46, since the two-shear product has trace 3 and determinant 1.

## Exhaustive certificate (JavaScript)

The following evaluates one member per complementary pair, counts all multiplicities, and recovers all four independently known total counts as checks on coordinates and twist signs. All intermediates are exact integers in JavaScript Number: a product entry is at most 2^46, multiplications are by bits, and each nonnegative running sum is bounded by the final sum in the table, below 2^53.

```js
for (const [u,v] of [[0,0],[0,1],[1,0],[1,1]]) {
  let lo=Infinity, hi=0, nlo=0, nhi=0, total=0;
  const x=[],y=[],dq=[],dp=[];
  for(let i=0;i<23;i++){
    x[i]=5*i%23; y[i]=(x[i]+1)%23;
    dq[i]=u*(y[i]===0); dp[i]=v^(u*(y[i]>=19));
  }
  for(let m=0;m<(1<<22);m++){
    let a=1,b=0,c=0,d=1;
    for(let i=0;i<23;i++){
      const z=(m>>>x[i])&1;
      let ab=a+b, cd=c+d;
      if(z){b=a; a=ab; d=c; c=cd;}
      else {a=b; b=ab; c=d; d=cd;}
      const s=(m>>>y[i])&1, f=s^dq[i], g=s^dp[i];
      ab=a+b; cd=c+d;
      if(g){b=f?a:b; a=ab; d=f?c:d; c=cd;}
      else {a=f?a:b; b=ab; c=f?c:d; d=cd;}
    }
    const t=a+d; total+=2*t;
    if(t<lo){lo=t; nlo=0;} if(t===lo)nlo+=2;
    if(t>hi){hi=t; nhi=0;} if(t===hi)nhi+=2;
  }
  console.log(u,v,lo,nlo,hi,nhi,total);
}
```

This is a quantitative precoloring interface for the finite Golay triangle patch, not a decomposition of Darby's ordinal graph. Its extension margin depends on the seam transport, not just the local face relations or the unconditioned partition sum.
