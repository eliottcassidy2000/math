# One parity fan gives sharp four-error correction at Mersenne orders

At order n=2^k−1, k≥3, use the marked cyclic interval base bank and read only its first informative binary orientation digit. With all base pairs and all base–extra pairs, exactly **k+1 extra legal fans** are necessary and sufficient for correcting four arbitrary wrong bits. The construction has distance exactly **nine** with no extra–extra readings. The lower bound on the number of extra fans still applies if all their mutual readings are allowed. It does not claim optimality for entirely different or adaptive probe architectures.

## A legal parity extension

Use [Parmenides's Mersenne finite-field bank](https://github.com/eliottcassidy2000/abstract-structures/blob/8f7aaef9814476f4bef70ef6f28fe77d6f6dffd6/concepts/marked-binary-matrix-halves/dyadic-singer-fan-error-correction.md): the k quotient-coordinate fingerprints f_i run through all nonzero binary k-words. A physical fan for each field-linear binary functional is the complement of its support on the nonzero field elements, because a nonzero functional has 2^(k−1) ones and the desired fan size is 2^(k−1)−1. Add the sum of the k functionals. It is nonzero and hence physically legal. In the old frame its fingerprint bit is the sum of the first k bits, up to the irrelevant choice of constant representative. Choose the representatives with even parity, so the new fingerprints have pairwise Hamming distance at least two.

A normalized difference M of base words is an even-degree graph over F₂, and every such graph is the difference of actual regular tournaments by invertibility of the old interval frame on the quotient and Eulerian orientation of a flip set and its complement. Old–extra readings from a coefficient column u are Mu. Each column Mu has even weight; the row at vertex i is the sum of the fingerprints of its neighbors. We count Hamming distance in the full retained bank.

- Three old edges form a triangle. For its three fingerprints each pair differs in at least two coordinates. Because a varying binary coordinate contributes exactly two of the three pair distances, there are at least three varying coordinates. Each gives two extra changes, yielding at least 3+6=9.
- Four old edges form a square. The two differences of opposite fingerprints each appear twice among the vertex rows, adding at least eight changes.
- Five to eight old edges force a degree-two vertex. Otherwise every touched vertex has degree at least four, which requires at least five touched vertices and ten edges. The two neighbors at the degree-two vertex differ in at least two coordinates, so at least two Mu columns each add at least two extra reads. Even the five-edge case then reaches nine.
- Nine or more old edges need no extra changes.

Equality without extra–extra pairs comes from a triangle on the k-bit unit words e₁,e₂,e₃. All have parity bit one; exactly three coordinates vary. This is a legal base difference. Hence four errors are correctable, and five are not uniformly correctable by this bank of readings.

## No k-fan solution, even with extra–extra pairs

Any architecture here correcting four errors must avoid a completely hidden triangle and square. Three repeated fingerprints would give one; two duplicated classes would give the other, using the opposite pairs of a square. So it has at least n−1=2^k−2 distinct fingerprints and therefore at least k additional fans. If it has exactly k, at most two points of the k-cube are unused. Partition that cube into coordinate two-dimensional faces by fixing all but two bits. There are at least two faces, so some face contains at least three distinct present fingerprints. Take the corresponding legal base triangle. At most two bit positions vary, so its base–extra part changes at most four reads. Its extra–extra value at (u,v) is the alternating two-by-two determinant of their differences on the triangle, and vanishes if either bit is constant there. There is only one pair of varying bits; the entire word therefore changes at most 3+4+1=8 readings, still too few for uniform four-error correction.

## Exact seven-vertex replay

Enumerate the 32,767 nonzero even-degree graphs of the old seven-probe frame. Distance is invariant under permuting the fingerprint labels, so use numerical order of the field words for this computation. The proof above handles legality and every k.

```js
const n=7, E=[];
for(let i=0;i<n-1;i++)for(let j=i+1;j<n-1;j++)E.push([i,j]);
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
let d=Infinity, count=0, hist={};
for(let mask=1;mask<(1<<E.length);mask++){
 const B=Array(n).fill(0), parity=Array(n).fill(0);
 let base=0;
 function add(i,j){B[i]^=1<<j;B[j]^=1<<i;parity[i]^=1;parity[j]^=1;base++;}
 for(let e=0;e<E.length;e++)if(mask>>e&1)add(...E[e]);
 for(let i=0;i<n-1;i++)if(parity[i])add(i,n-1);
 if(parity.some(Boolean))throw Error("unbalanced");
 const H=Array.from({length:n},(_,i)=>(i+1)+(wt(i+1)%2)*8);
 let mass=base;
 for(const row of B){
  let s=0;for(let j=0;j<n;j++)if(row>>j&1)s^=H[j];
  mass+=wt(s);
 }
 d=Math.min(d,mass);hist[mass]=(hist[mass]??0)+1;count++;
}
if(d!==9||count!==32767)throw Error("wrong distance");
console.log({d,count,nearest:hist[d]});
```
