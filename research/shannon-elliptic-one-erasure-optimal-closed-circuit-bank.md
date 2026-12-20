# Optimal unrestricted one-erasure elliptic trace banks via closed binary circuits

The [basis-preserving Sperner construction](https://github.com/eliottcassidy2000/math/blob/e4d636f169a7a5fe4aaff835e5c15c129b19931a/research/shannon-elliptic-sparse-multiquadratic-lanes-and-sperner-erasure.md) needs fourteen lanes for all nine CM fields when the original nine dual basis lanes are retained. Allow the bank itself to rearrange. **Thirteen lanes are necessary and sufficient.** The improvement is a binary Hamming/closed-circuit phenomenon, not a new theorem on BSD.

More generally suppose the rank-d multiquadratic quotient has d independent rational CM characters (3≤d≤9 in the rational elliptic setting). The exact unrestricted minimum size of a bank that still identifies every rational elliptic isogeny class after erasing one whole lane is

```
n = d + m,
m = min {s : d+s ≤ 2^s−1}.
```

The construction works for any rank d≥3 with fewer than d CM characters as well; the lower bound stated here assumes a full CM basis.

## Proof: a dual circuit and a Hamming bound

Use the criterion from [Riemann](https://github.com/eliottcassidy2000/math/blob/38b0e6fb901e812284cfa5e653cffbfa32451989/research/riemann-elliptic-multiquadratic-lanes-and-unique-mod24-triple.md). Choose coordinates dual to the d CM characters, and let S be a set of n lane columns in F2^d. Let C be their binary length-n row code, and write c_i for the ith row. Erasure-robustness is equivalent to:

* Every nonzero word of C has weight at least two, to preserve full spanning after losing one column.
* For each CM row c_i, every word c outside span(c_i) has at least two ones on the complement of supp(c_i), to preserve the span of the visible kernel after any one erasure.

Because S spans, C has dimension d. Let H be a parity-check matrix of rank m=n−d. The first condition implies its columns are nonzero. If two parity-check columns H_j=H_k, then the length-n word with ones at j,k is in C. For each CM row, its bits at j,k must agree: if they differed, this weight-two word would have exactly one one outside the row's support, contradicting the second condition. When all d rows are CM, this forces the **lane columns S_j=S_k**, impossible because the bank is a set of distinct classes. Hence the parity-check columns are distinct nonzero m-bit vectors, so n≤2^m−1. This proves the lower bound without assuming the bank contains the old minimal basis.

For the upper bound construct H with n distinct nonzero columns corresponding to integers 1,...,n in F2^m. At the exceptional endpoint n=2^(m−1)+1, replace the column 2^(m−1)−1 by 2^(m−1)+2. This exception only arises at m≥4 for d≥3. In either case the set includes all m binary basis vectors. For each other column v take the three-column dependency (v, highest power of two in v, v minus that power). All three columns are present, and their associated row in C has ones precisely there. The d rows are independent by triangularity in the largest column label and therefore form a basis of C.

Each such support is a closed 3-element circuit: its span has exactly three nonzero binary vectors, all those already present. Therefore the only codewords supported entirely on it are 0 and the circuit itself. A codeword with exactly one one outside it would require that outside parity-check column to lie in its span, impossible by closedness. These are exactly the robust CM kernel conditions. The full row code has no weight-one word. Finally its generator columns are distinct and nonzero: otherwise C-perp would have a weight-one or weight-two word. Every nonzero linear functional on the parity-check column set has weight at least three: on the complete lower binary hyperplane a nonzero lower component has weight 2^(m−2), with at most one deleted column in the exceptional case; a functional supported solely on the highest bit has at least three upper columns. For m=3 (d=3,4) no exceptional deletion occurs. Thus C-perp has minimum distance ≥3, proving that the constructed generator columns are a genuine set of lanes.

The d=9 case uses the 13 nonzero 4-bit columns labelled 1,...,13. The nine CM-coordinate generator rows are the triples
```
3,2,1
5,4,1
6,4,2
7,4,3
9,8,1
10,8,2
11,8,3
12,8,4
13,8,5
```
In nine-bit mask notation, the resulting thirteen Frobenius lanes are
```
19,37,73,142,258,4,8,496,16,32,64,128,256
```
Thus the unique nine-lane backbone is not required. The density of this globally optimal robust bank is 13/512, versus 14/512 when the backbone is forced. The minimum sizes for d=3,...,9 are 6,7,9,10,11,12,13. Exact infinite traces on the retained lanes suffice by the criterion; this is not a finite rank test.

## Exact finite checks

```js
function build(d){let m=1;while(d+m>2**m-1)m++;let n=d+m,vs=Array.from({length:n},(_,i)=>i+1);if(n===2**(m-1)+1){vs=vs.filter(x=>x!==2**(m-1)-1);vs.push(2**(m-1)+2)}let rows=vs.filter(x=>(x&(x-1))!==0).map(x=>[x,2**Math.floor(Math.log2(x)),x-2**Math.floor(Math.log2(x))]);if(rows.length!==d||rows.some(R=>R.some(v=>!vs.includes(v))))throw Error("build");let S=vs.map(v=>rows.reduce((z,R,i)=>z+(R.includes(v)?2**i:0),0));return{d,m,n,vs,rows,S}}function check(d,r){const o=build(d),S=o.S;if(new Set(S).size!==S.length||S.includes(0))throw Error("not a set");function parity(x){let y=0;for(;x;x&=x-1)y^=1;return y}let min=Infinity;for(let x=1;x<2**d;x++){let wt=S.filter(v=>parity(x&v)).length;if(wt<2)throw Error("global");for(let i=0;i<r;i++)if(x!==2**i){let w=S.filter(v=>!(v&(2**i))&&parity(x&v)).length;min=Math.min(min,w);if(w<2)throw Error("kernel")}}return{...o,min}}
const expected=[6,7,9,10,11,12,13];
for(let d=3;d<=9;d++){const r=check(d,d);if(r.n!==expected[d-3])throw Error("minimum");console.log(r);}
```

This checks every nonzero dual character and every CM kernel against the constructed bank. The theorem makes the finite graph dictionary concrete: columns of the dual matrix are projective points, while the CM characters are independent closed triangle circuits. Losing a named tournament lane does not destroy a stabilizer span because a binary line has no missing fourth nonzero point.
