# A dyadic binary-tail edge needs every free parity bit for any nontrivial ascent budget

[The exact binary-tail replay](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/gilbreath-five-bit-six-reads-through-five-million.md) charges one unit of half-slack exactly when a true binary height changes from 0 to 1. This note isolates a limit of replacing that replay by a few linear summaries. An edge of the dependency triangle is a **unique** path; the result concerns that marked path, not the minimum over many candidate paths from other starting points.

The source-first bridge is [binary seam erasure versus weighted seam erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md). Here even the true row is binary: what disappears is an accumulated *directional* cost, not a slope of a nonbinary row.

## The exact test

Write D for adjacent XOR. Consider an arbitrary binary row a of length L+1, and suppose the left edge starts and ends at the same known bit. The edge trace is v_j=(D^j a)_0 for 0≤j≤L. This map is triangular over F₂, since the coefficient of a_j in v_j is one and no later a occurs. Thus the trace, or equivalently (v_0,w_1,…,w_L) with w_j=v_j XOR v_(j−1), is an invertible linear change of coordinates. The endpoint promise is exactly that w has even weight. An edge with t toggles has exactly t/2 upward transitions under this promise.

For L a power of two, L≥2, testing whether there are at most r ascents, for **any** integer 0≤r<L/2, needs exactly **L−1 adaptive parity reads** in the worst case, even given the two endpoint bits and with unrestricted parity masks on the row. Equivalently it costs L−1 to decide if a positive integer entering half-slack between 1 and L/2 survives this named edge. The extreme left input bit is known, and the rightmost input bit is also known: by the dyadic Rule 90 identity, v_L=a_0 XOR a_L. There is still no saving on the free bits. At length 16 all eight nonconstant budget tests require 15 parity reads.

**Proof.** On the promise domain, a parity decision tree's leaf is an affine subspace, possibly empty. If fewer than L−1 reads are made on every accepting path, every nonempty accepting leaf has even size. But the number of accepting inputs is
`sum_{j=0}^r binom(L,2j)`.
It is odd: every interior coefficient of (1+x)^L is even because over F₂ this polynomial is 1+x^L, and the sum includes weight 0 but excludes weight L. In fact *some accepting input* must require L−1 independent reads. Reading the L−1 free bits gives the reverse inequality. This argument allows adaptive, noiseless XOR queries; it is not just a fixed-bank pigeonhole bound.

Two extensions:
- For general L≥2, the same lower bound holds whenever `binom(floor(L/2)-1,r)` is odd, using the coefficient of x^(2r) in (1+x)^L/(1+x²) over F₂. In particular it holds at L=2^k+1 as well (with the same test range 0≤r<floor(L/2)). Even parity of the count alone gives no upper bound.
- For disjoint promised edges from disjoint base intervals, testing whether **all** pass needs the sum of their free dimensions when each test has odd acceptance count. Their accepting set has odd cardinality, so the same argument defeats adaptive XORs pooled across intervals. Testing whether **any** passes has the same worst-case bound by applying the reasoning to the odd rejecting set. Neither statement assumes independent masks; only the Cartesian product of allowed inputs is needed.

## Exact replay

This Node-compatible script enumerates all 32,906 promised input rows for L=2,4,8,16, reconstructs each physical boundary trace, and compares every ascent count and partial sum with the binomial argument.

```javascript
// Boundary starts and ends at zero; exterior data are fixed.
function edge(a) {
  const seq=[a[0]];
  while(a.length>1){a=a.slice(1).map((b,j)=>a[j]^b); seq.push(a[0]);}
  return seq;
}
let tested=0;
for(const L of [2,4,8,16]) {
  const counts=Array(L/2+1).fill(0), observed=new Set();
  for(let mask=0;mask<(1<<(L-1));mask++) {
    const a=[0,...Array.from({length:L-1},(_,j)=>(mask>>j)&1),0];
    const s=edge(a);
    if(s[0]||s[L]) throw Error("endpoint");
    observed.add(s.join(""));
    const k=s.filter((v,i)=>i>0&&v>s[i-1]).length;
    counts[k]++; tested++;
  }
  if(observed.size!==(1<<(L-1))) throw Error("trace");
  let c=1,k=0,total=counts[0];
  for(let j=1;j<=L;j++){
    c=c*(L-j+1)/j;
    if(j%2===0){
      if(counts[++k]!==c) throw Error("histogram");
      if(k<L/2 && !((total+=c)%2)) throw Error("parity");
    }
  }
  if(counts[0]!==1) throw Error("zero");
  console.log(L,counts.join(","));
}
console.log("checked",tested,"input rows");
```

The length-16 histogram from zero to eight ascents is 1, 120, 1820, 8008, 12870, 8008, 1820, 120, 1. The dyadic endpoint sees no difference among these rows. This is a synthetic binary-tail lower bound, not a claim that the actual prime tail occupies the full affine space, nor that finding a cheaper path in the interior is equally hard. A prime-specific compression would therefore need information beyond such fixed endpoint values and unrestricted low-rank parity summaries.
