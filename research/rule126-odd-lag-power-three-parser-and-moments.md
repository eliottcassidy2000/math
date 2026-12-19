# Rule 126 stable odd-lag counts are pure powers of three

[Shannon's four-carry reader and doubling law](https://github.com/eliottcassidy2000/math/blob/89c961342e1ccf496dd9641a62be458073b5216b/research/rule126-cross-reset-stable-lag-doubling-and-carry-reader.md) can be reduced further. For odd lag h=2g+1, read the ordinary binary digits of g from least to most significant, with **no leading zero padding**. Start in state S, multiply the running weight along the following edges, and use an empty product at g=0.

| State | next bit 0 | next bit 1 |
|---|---|---|
| S | A, weight 1 | B, weight 1 |
| A | A, weight 3 | S, weight 1 |
| B | S, weight 1 | B, weight 3 |

The resulting weight is exactly C(2g+1). In particular every stable odd-lag count is a power of three, with an explicit binary parsing rule for the exponent. By Shannon's doubling rule this classifies all possible nonzero counts: a pure power of three at odd lag and twice a power of three at even lag.

This is the stable **exact-lag total**, not a claim about retaining the actual column as in Hadamard's transducer. It concerns Rule 126 only.

## From a carry sum to three states

For h=2g+1 the two terms in the published reader have (A,B)=(g,g) and (g+1,g−1). Fold parameter generation into the four-carry bank. The current h bit is the previous g bit, with the initial h bit 1. A and B carry respectively tiny signed increments (+1,−1) in the second term and (0,0) in the first. Start the two routes at (hbit, A-carry, B-carry, inner carry)=(1,0,0,0),(1,1,−1,0). Exactly 15 joint states are reachable. At the end supply two zero bits to flush the delayed h-bit and the possible A carry. A surviving B borrow means the negative B case, excluded in the original reader. The ordinary carry masks then give the terminal vector.

For a row state of this linear machine, keep the five continuations with suffixes empty, 1, 01, 11, and 011 (suffixes read in chronological order, low bit first). Write these five output values as (v0,v1,v2,v3,v4). The exact transitions for appending one actual g bit are

    0: (v0, v2, 4v2−4v1+v3, v4, 4v2−4v1+v3)
    1: (v1, v3, v1, 4v3−4v1+v4, v3).

The initial vector is S=(1,1,1,3,1). Write B=(1,3,1,9,3) and A(t)=(1,t,3t,t,3t). Then S goes to A(1) or B, B goes to S or 3B, and A(t) goes to A(3t) or tS. Thus an unfinished zero run holds its factor in t. For the ordinary expansion of g>0 the last bit read is 1, so the run always either completes or never starts; the displayed three-state machine may charge each zero-loop factor immediately. The empty word has count one.

## Exact moment and exponent laws

Replace loop weight three by an indeterminate z. For g with exactly n binary digits, this gives the distribution polynomial of log₃ C(2g+1). After j free digits write s_j for state S mass and t_j for total mass of A and B. Then

    (s_0,t_0) = (1,0),
    s_(j+1) = t_j,       t_(j+1) = 2s_j + z t_j.

The final digit must be 1, hence the polynomial for length n≥1 is

    L_n(z) = s_(n−1) + (1+z)t_(n−1)/2.

Symmetry gives equal A and B mass before this final digit, so the coefficients are integers. Summing 1+Σ L_n over bit lengths includes g=0. In particular taking z=3^p gives the p-th dyadic moment of the odd-lag counts. Its growth factor per bit is (3^p + sqrt(3^(2p)+8))/2 for p≥0. The degree is n−1, attained at the all-ones g, so the sharp maximum for n digits is 3^(n−1).

## Finite certificate

Here is the complete small integer check of the five-coordinate quotient. The state transitions can also be regenerated directly using the published four-carry reader with the tied parameters just described. The terminal vector shown is obtained by the stated two-zero flush.

~~~js
const E=[[[2],[3]],[[4],[5]],[[2,6],[0]],[[7],[8,3]],[[4,9],[10]],[[11],[12,5]],[[6,6,6],[0,10]],[[2],[3]],[[7,11],[8,8,8]],[[9,9,9],[0,10]],[[13],[14]],[[13],[14]],[[7,11],[12,12,12]],[[13,6],[10]],[[11],[8,14]]], end=[1,0,1,1,0,0,0,1,1,0,0,0,1,0,0];
const C=[[1,0,1,1,0,0,0,1,1,0,0,0,1,0,0],[1,0,1,2,0,1,1,1,3,1,0,0,3,0,1],[1,0,2,1,1,0,3,1,1,3,0,0,1,1,0],[2,1,1,5,0,4,1,2,9,1,1,1,9,0,4],[1,0,2,2,1,1,3,1,3,3,0,0,3,1,1]], L=[[[1,0,0,0,0],[0,0,1,0,0],[0,-4,4,1,0],[0,0,0,0,1],[0,-4,4,1,0]],[[0,1,0,0,0],[0,0,0,1,0],[0,1,0,0,0],[0,-4,0,4,1],[0,0,0,1,0]]];
const T=(x,b)=>E.map(q=>q[b].reduce((s,j)=>s+x[j],0));
const words=["","1","01","11","011"];
for(let j=0;j<5;j++){
 let x=end;for(const b of [...words[j]].reverse())x=T(x,+b);
 if(String(x)!==String(C[j]))throw Error("wrong continuation");
}
for(let b=0;b<2;b++)for(let j=0;j<5;j++){
 const x=T(C[j],b);
 if(x.some((a,i)=>a!==C.reduce((s,v,k)=>s+v[i]*L[b][j][k],0)))
   throw Error("observable closure");
}
if(C.map(x=>x[0]+x[1]).join()!=="1,1,1,3,1")throw Error("bad initial state");
~~~

The five-coordinate reduction keeps just the continuations needed for counting; it does not identify the earlier reset address or the column.
