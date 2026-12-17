# Keep the wiring: an exact small cokernel for several intervals in one column

[Littlewood's winding rule](https://github.com/eliottcassidy2000/math/blob/1c49acc65698fad01d129d78b1eeea2a65bc5ff7/research/littlewood-crt-interval-winding-and-cyclic-parity-readout.md) gives one possible torsion factor in an interval bank, and [Lagrange's reflected off-grid chart](https://github.com/eliottcassidy2000/math/blob/0e2e401db3189e599bcff197131585750ed0a042/research/lonely-runner-reflected-crt-off-grid-torsion-and-primitive-band.md) identifies when a change in physical starts kills it. Here is an exact extension to arbitrary columns, including several disjoint intervals that still constitute **one** read. Its only final matrix has c rows, where c is the number of components of the one-interval forest.

Work on a cyclic row order of size n and apply D e_i=e_i−e_(i+1). Choose a spanning forest from the endpoints of the single-interval columns. If a forest edge represents [a,a+L), oriented a→b, assign integer potentials P_b=P_a+L, rooting each component with P_i=i. Then P_i≡i mod n. Associate to any integer column v:
```
gamma_C(v) = sum over i in component C of (Dv)_i,
w(v) = (sum_i v_i + sum_i P_i (Dv)_i)/n.
```
The second entry is integral since the numerator is zero mod n, including across the cyclic wrap. The first entries sum to zero, so omit one component. This gives a map to Z^(c−1)⊕Z. Each forest column maps to zero. Conversely if all component totals vanish, Dv is generated integrally by the forest incidences; subtract the corresponding columns, leaving a constant vector. The last coordinate of the all-ones vector is one, so vanishing of the last entry precisely kills that residual. The map is surjective: lift any desired zero-sum component totals into the image of D, then adjust w by adding a constant. Therefore the map is an exact integral quotient by the forest.

In this compressed matrix all remaining one-interval columns have zero component charges and scalar equal to their signed fundamental winding (including a full loop). Replace these scalars by their gcd g. For a multi-interval column add its charges and windings **before** imposing one relation. If there are k exceptional multi-interval columns, there are only k+1 remaining relation columns, with the baseline column (0,…,0,g) omitted if zero. In particular at most k+1 independent torsion factors can remain, despite any number of rows and simple intervals. Component charges are essential as soon as several subintervals share an unknown coefficient.

## One exceptional column can already produce two torsion factors

At n=5 take the four one-interval columns with (start,length) `(0,4), (4,3), (2,3), (1,2)`. The first, second and fourth form the forest with components {0,2,4} and {1,3}, and potentials (0,1,7,3,4). The third column has winding 2 and zero component charges. Append the exceptional binary column supported on {4,0}∪{2}: two cyclic intervals, one read. Its component charge on {0,2,4} is 2 and its winding is 2. The reduced columns are (0,2) and (2,2); the quotient is (Z/2)^2. This demonstrates sharpness of the k+1 bound already at k=1, not just rank loss at a single prime.

With no limit on the number of exceptional columns, two disjoint ordinary intervals per column suffice to realize **every finite abelian group** as a binary bank cokernel. For each desired cyclic factor Z/d take a separate consecutive block of length d+1 and the columns of J−I on that block. Each is the block minus one point, at most two intervals. The column relations say all basis generators equal the sum of the generators on that block, leaving one generator of exact order d. Direct sums of blocks give the desired group. This is a bank construction, not a claim that two actual runner speeds realize all those groups.

## Tiny exact replay

```js
const n=5,P=[0,1,7,3,4],C=new Set([0,2,4]);
const arc=(a,l)=>Array.from({length:n},(_,i)=>+((i-a+n)%n<l));
const row=v=>{let c=0,w=0;for(let i=0;i<n;i++){
 let y=v[i]-v[(i+n-1)%n];if(C.has(i))c+=y;w+=v[i]+P[i]*y;
}if(w%n)throw Error("noninteger");return [c,w/n]};
let A=[[0,4],[4,3],[2,3],[1,2]].map(([a,b])=>row(arc(a,b)));A.push(row([1,0,1,0,1]));
if(JSON.stringify(A)!=="[[0,0],[0,0],[0,2],[0,0],[2,2]]")throw Error(A);
```
