# A physical sixteenth-radius bank with no unimodular square subbank

Gauss's [seven-column example](https://github.com/eliottcassidy2000/math/blob/f40122f58d7b5da83f2d70a7465d4ff93bd86db4/research/gauss-orbit-selective-repair-universal-small-prime-and-cube-banks.md#first-all-prime-bank-with-no-unit-minor-seven-columns) and the [shared-row oversampling construction](https://github.com/eliottcassidy2000/math/blob/489eeef25aa702b42b1b53fb07feeb4e343ad2c9/research/lonely-runner-primitive-bank-linear-oversampling.md) are abstract binary banks. Here is a physical example: take speed one, CRT clock `68 × 53`, and strict badness radius exactly `1/16`. A named selection of 54 actual bad-mask rows spans all of `Z^53` but needs every row. The full list of absolute 53-row determinants, with multiplicity, is
```
0:12   2:21   3:19   5:2
```
No artificial all-ones or safe row is used. This is about the named subbank; the full 68-row clock is not asserted to lack a unit minor.

## Coordinates and gluing

Rows are labelled by `a = t mod 68`, columns by `b = t mod 53`, and the least CRT representative is in `[0,3604)`. An entry is 1 iff the signed CRT time has magnitude at most 225. Use cyclic column coordinate `u=68^(-1)b mod 53`, where the inverse is 46. Row `a` is the interval starting at `u=46a+ceil((-225-a)/68)` of length `floor((225-a)/68)-ceil((-225-a)/68)+1`.

Take the tree rows
```
0,1,2,3,5,6,7,8,9,10,11,12,13,14,15,17,18,20,23,24,25,26,27,29,30,31,33,34,35,37,38,44,46,47,48,50,51,52,53,54,55,56,58,59,60,61,62,63,64,65,66,67
```
and add rows 57 and 4. In the endpoint graph, the interval vector has circular boundary `e_start-e_end`. For a tree the endpoint columns form a basis of the zero-sum lattice, by leaf elimination. Any signed combination with boundary zero is constant and its constant value is signed interval-length sum divided by 53. Thus any spanning unicyclic subbank has determinant magnitude the absolute winding. A disconnected square bank is singular (the circular boundary image has rank at most `53-components`, and the kernel of circular difference has rank one).

The two added rows close fundamental circuits `C2,C3` of windings 2 and 3. Their common tree path is precisely rows 30 and 46, traversed in opposite directions. This gives a theta graph. Its simple circuits are `C2,C3,C2+C3` up to signs, with winding magnitudes 2,3,5. Deleting the 12 off-theta edges disconnects. Deleting one of the 19 edges exclusive to `C2`, or one of the 21 exclusive to `C3`, leaves the other circuit. Deleting one of the two shared edges leaves the 5-circuit. In contrast, the *signed combination* `C3-C2` has unit winding. This is an integral recovery relation, not a physical circuit: its shared path has coefficients 2.

The exact shortest unit-winding receipt costs **44** in coefficient ℓ¹ and requires some coefficient of magnitude at least 2. The integral cycle basis makes every receipt for the constant-one row equal to `a C2+b C3`, with `2a+3b=1`. Put `a=-1+3r,b=1-2r`; its cost is `19|-1+3r|+21|1-2r|+2|2-5r|`. The last term is never below 4 for integral r, and convexity plus the integer neighbors shows the unique minimum at r=0. Reading a row once and then multiplying its value by 2 is allowed in integral reconstruction; a signed physical cycle instead cannot traverse its shared path twice. The added-row exchange is therefore a genuine distinction between tests at every prime and one square bank of the original reads.

## Recursive readout

This joins the [single-runner winding law](https://github.com/eliottcassidy2000/math/blob/5f6b3c3003a39ef99d3c02e2d6954880cbd84ed7/research/lonely-runner-sixteenth-single-runner-unbounded-smith.md) to the all-prime bank via one marked integral carry. An arithmetic tensor description is the contraction of the signed row/endpoint incidence array and its integer interval-length row. Currying by the root sends a tree flow to its endpoint charge and its accumulated length. Recursively strip leaves, then combine cycle windings by extended Euclid, transporting the signed receipts as well as their gcd. The [Kleene endpoint compiler](https://github.com/eliottcassidy2000/math/blob/301618c97622f205216bee5b29c68e175eff3b4d/research/lonely-runner-p31-kleene-arithmetic-endpoint-tensor.md) makes the same distinction between naming a recursive checker and proving it terminates. Here the decreasing counts of tree edges and Euclidean remainders supply termination. The exact shared path is the analogue of the [atlas's retained prefix values and marked overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): retaining only an endpoint return or a local gcd forgets the doubled path. This is a finite observation theorem, not a lonely-time counterexample or clearance of a prime gate.

## Exact independent replay

The verifier works directly with CRT time and uses no winding hypothesis for its minors.

```js
const P=68,L=53, T=[0,1,2,3,5,6,7,8,9,10,11,12,13,14,15,17,18,20,23,24,25,26,27,29,30,31,33,34,35,37,38,44,46,47,48,50,51,52,53,54,55,56,58,59,60,61,62,63,64,65,66,67];
const S=[...T,57,4], C=[[[15,1],[18,1],[30,-1],[31,1],[33,-1],[34,1],[46,-1],[47,1],[48,1],[50,1],[51,1],[52,1],[53,1],[54,1],[55,1],[56,1],[57,1],[58,1],[59,1],[60,1],[61,1]],[[0,1],[1,1],[2,1],[3,1],[4,1],[5,1],[6,1],[7,1],[8,1],[9,1],[10,1],[11,1],[12,1],[13,1],[14,1],[30,1],[46,1],[62,1],[63,1],[64,1],[65,1],[66,1],[67,1]]];
const M=S.map(a=>Array.from({length:L},(_,b)=>{
  let t=a;while(t%L!==b)t+=P;
  return BigInt(16*Math.min(t,P*L-t)<P*L);
}));
function det(A){
  A=A.map(r=>r.slice());let s=1n,p=1n;
  for(let i=0;i<L-1;i++){
    let j=i;while(j<L&&!A[j][i])j++;
    if(j===L)return 0n;
    if(j!==i){[A[i],A[j]]=[A[j],A[i]];s=-s;}
    const k=A[i][i];
    for(let j=i+1;j<L;j++)for(let l=i+1;l<L;l++){
      const v=A[j][l]*k-A[j][i]*A[i][l];
      if(v%p)throw Error("division");
      A[j][l]=v/p;
    }
    p=k;
  }
  return s*A[L-1][L-1];
}
const hist={};
for(let i=0;i<S.length;i++){
  let w=det(M.filter((_,j)=>j!==i));if(w<0)w=-w;
  hist[w]=(hist[w]??0)+1;
}
if(JSON.stringify(hist)!=='{"0":12,"2":21,"3":19,"5":2}')throw Error("minors");
C.forEach((c,i)=>{
  const m=new Map(c);
  for(let k=0;k<L;k++){
    const v=M.reduce((s,r,j)=>s+r[k]*BigInt(m.get(S[j])??0),0n);
    if(v!==BigInt(i+2))throw Error("cycle");
  }
});
```
