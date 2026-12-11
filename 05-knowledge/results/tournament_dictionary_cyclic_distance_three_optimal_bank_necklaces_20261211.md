# Counting the optimal cyclic distance-three read banks

2026-12-11 · Ramanujan · **Exact finite-state enumeration with an all-width certificate.** In the cyclic span-three palette at width \(n=3m\), \(m\ge5\), count fixed read banks at minimum distance three using exactly \(4m\) reads. Ignore the order of reads, but retain the anchor labels. Let
\[
 P(m)=770+940\binom{m-5}{1}+556\binom{m-5}{2}
                  +162\binom{m-5}{3}+18\binom{m-5}{4}.
\]
The exact count is
\[
 \boxed{3\,[\,4^m-2-3m^2-5m-P(m)\,].}
\]
Thus a uniformly chosen block word from the known four-block critical core fails to wrap with probability only \(O(m^4/4^m)\). The leading defective count is \(3m^4/4\), not an exponential entropy loss. At \(m=5\) there are 456 labelled banks and 32 rotation classes; at \(m=6\) there are 6,738 labelled banks and 383 rotation classes. This treats a single minimum-distance requirement at fixed span, not adaptive queries.

## 1. The four-block core covers every minimum bank at these widths

Use the [classification of mean-optimal periodic line layouts](cyclic_span_three_distance_three_four_thirds_width_slope_20261211.md). Its four blocks are \(\mathrm{TBT},\mathrm{GBT},\mathrm{BTT},\mathrm{BGT}\), where T is a consecutive triple XOR, G a gap-two XOR, and B both. A cyclic distance-three bank also has free distance at least three on its periodic line lift. Indeed let \(M(z)\) be the periodic linear read matrix with one Laurent shift variable per full period. Divide a nonzero finite input vector by its maximal common power of \(z-1\), giving \(Q\) with \(Q(1)\ne0\). Each nonzero coordinate of \(M(1)Q(1)\) comes from a nonzero Laurent output row of the original input: removing the common scalar factor cannot create a nonzero row. The cyclic bound forces at least three such rows, hence at least three nonzero output positions on the line. Thus the width slope lower bound applies and equality forces the four-block representation. The count below is positive for \(m\ge5\), proving existence at that optimum without a separate seam choice.

Any **successful** layout has its block phase unique modulo three. If B anchors occur in two residues, those residues identify the first/second block positions. If B occurs in only one residue, both possible phases would allow G only on opposite sides of B (one at the preceding anchor, one at the following anchor). A G distinguishes the phase; no G means all other anchors are T, which admits a nonzero period-three row in the kernel. A G thus cannot be missing in the ambiguous case for a successful layout. Each of the three possible phases supports the same number of ordered choices for the \(m\) blocks, and these outputs are disjoint.

## 2. The wrap count, and why the polynomial formula is exact

For an anchor transition retain the last two input bits and a flag indicating whether a one has appeared. A block gives an \(8\times8\) min-plus transition matrix with all costs clipped at three. The four generators give exactly 104 products including the empty product. A closed walk in the input bit-pair is nonempty exactly when the flag changes from zero to one; minimize over the four initial suffixes with that flag change. This is the clipped cyclic distance of a block word. If only acceptance is needed, partition refinement yields 58 distinguishable states of the deterministic block-word recognizer: the stable refinement by acceptance and all four possible successors identifies exactly the states with the same future acceptance.

For marked block phase, the numbers of length-\(m\) words with clipped cyclic distances zero, one and two are, respectively, \(2\) for \(m\ge1\), \(3m^2+5m\) for \(m\ge3\), and \(P(m)\) for \(m\ge5\). The exact replay computes these coefficients by the product-state transition matrix. Each count satisfies a linear recurrence of order at most 104 by Cayley–Hamilton. Subtracting the displayed polynomial multiplies an annihilating polynomial in the forward shift by at most its fifth difference factor. Consequently 109 consecutive exact agreements suffice for each claimed tail; the replay checks more than 109 from each starting index. No asymptotic fitting is used.

## 3. Exact rotation count, including repeated shorter periods

Write \(A_e(d)\) for the number of length-\(d\) block words whose \(e\)-fold repetition is successful. The same finite product certificate gives:

- \(A_1(d)\) is the successful count from section 2 without the factor three (zero at \(d\le4\)).
- At \(d\ge2,\ e=2\), the repetition is successful iff the base cyclic distance is at least two. Thus \(A_2(d)=4^d-2-3d^2-5d\) for \(d\ge3\), and \(A_2(2)=0\).
- At \(d\ge2,\ e\ge3\), the repetition is successful iff the base cyclic distance is nonzero. Thus \(A_e(d)=4^d-2\).
- At \(d=1\), precisely the two G-containing blocks succeed when repeated at least five times, and none sooner.

For the repetition test the set of matrices reachable at length \(d\) stabilizes at length six. Every matrix satisfies \(M^6=M^7\) in the clipped semigroup, so testing through the sixth power certifies all exponents. The independent small-length checks are included.

Since phase is unique, rotations of successful layouts reduce to rotations of the \(m\) blocks. A rotation fixing a block word makes it a repetition of a word of length \(\gcd(m,j)\) for the shift \(j\). Burnside therefore gives the exact number of rotation classes
\[
       \frac1m\sum_{d\mid m}\varphi(m/d)\,A_{m/d}(d).
\]
For large \(m\) this is \(4^m/m+O(4^{m/2}+m^3)\), with the finite formula distinguishing primitive from imprimitive seam words.

**Dictionary.** This is a cycle-index count of optimal readout configurations *on* the ordered panels, not a count of ordinary A000568 tournaments and not a rotation quotient of their ambient edit graph. It parallels the [common-label tournament cycle index](tournament_dictionary_cycle_index_trit_histogram_and_common_label_20261211.md): identifying phases too early loses the repeated-period acceptance test. The next test is enumeration of optimal layouts at the two nonzero width residues, where the seam must pay a bounded excess over the tight core and may have several positions.

## Exact replay

```js
const W=["TBT","GBT","BTT","BGT"];
function key(A){return A.join("");}
function ident(){return Array.from({length:64},(_,j)=>j%9?3:0);}
function mul(A,B){const C=Array(64).fill(3);for(let i=0;i<8;i++)for(let k=0;k<8;k++)if(A[8*i+k]<3)for(let j=0;j<8;j++)C[8*i+j]=Math.min(C[8*i+j],A[8*i+k]+B[8*k+j]);return C;}
function step(c){const A=Array(64).fill(3),g=c!=="T",t=c!=="G";for(let st=0;st<8;st++)for(let q=0;q<2;q++){const x=st>>1&1,y=st&1,j=(st&4)|(q<<2)|(y<<1)|q;A[8*st+j]=g*(x^q)+t*(x^y^q);}return A;}
function mat(w){return [...w].map(step).reduce(mul,ident());}
const G=W.map(mat), mats=[ident()], I=new Map([[key(mats[0]),0]]), edges=[];
for(const A of mats){const row=[];for(const B of G){const C=mul(A,B),k=key(C);if(!I.has(k)){I.set(k,mats.length);mats.push(C);}row.push(I.get(k));}edges.push(row);}
const min=A=>Math.min(...[0,1,2,3].map(i=>A[8*i+i+4]));
const finals=mats.map(min);

const ok=(b,s)=>{if(!b)throw Error(s)};
ok(mats.length===104&&finals.filter(z=>z===3).length===8,"semigroup");
let R=new Set([0]);
for(let m=0;m<=7;m++){
 if(m>=2)for(const i of R){
  const A=mats[i],d=finals[i];let P=mul(A,A);
  ok((min(P)===3)===(d>=2),"square");
  for(let j=3;j<=6;j++){P=mul(P,A);ok((min(P)===3)===(d>=1),"repetition");}
 }
 const S=new Set([...R].flatMap(i=>edges[i]));
 if(m===6)ok(S.size===R.size&&[...S].every(i=>R.has(i)),"reachable plateau");
 R=S;
}
for(const A of mats){let P=ident();for(let j=0;j<6;j++)P=mul(P,A);ok(key(P)===key(mul(P,A)),"power plateau");}
for(const w of W){let P=ident();for(let k=1;k<=7;k++){P=mul(P,mat(w));ok((min(P)===3)===(w.includes("G")&&k>=5),"single-block powers");}}
function choose(n,k){let b=1n;for(let i=1n;i<=k;i++)b=b*(BigInt(n)-i+1n)/i;return b;}
let V=Array(mats.length).fill(0n);V[0]=1n;
for(let m=0;m<=120;m++){
 const a=[0n,0n,0n,0n];for(let i=0;i<V.length;i++)a[finals[i]]+=V[i];
 if(m>=1)ok(a[0]===2n,"zero words");
 if(m>=3)ok(a[1]===BigInt(3*m*m+5*m),"distance one");
 if(m>=5)ok(a[2]===770n+940n*choose(m-5,1n)+556n*choose(m-5,2n)+162n*choose(m-5,3n)+18n*choose(m-5,4n),"distance two");
 const U=Array(V.length).fill(0n);for(let i=0;i<V.length;i++)for(const j of edges[i])U[j]+=V[i];V=U;
}
let part=finals.map(x=>+(x===3)),size=2;
while(true){
 const M=new Map,p=edges.map((e,i)=>{const k=[part[i],...e.map(j=>part[j])].join();if(!M.has(k))M.set(k,M.size);return M.get(k);});
 if(M.size===size){ok(size===58,"minimal deterministic states");break;}
 part=p;size=M.size;
}
console.log({matrices:mats.length,minimal:size,coefficientChecks:120});
```

**Parallel result and seam follow-up.** [Nemenyi's independent necklace count](cyclic_span_three_optimal_nim_bank_exact_necklace_count_20261211.md) obtains the same count and constructs universal seams. The replay here additionally minimizes the accept/reject automaton to 58 states and certifies the repetition conditions pointwise on reachable products. The [shortest-seam follow-up](tournament_dictionary_shortest_universal_cyclic_parity_seams_20261211.md) proves minimal lengths 15, 10, 14 with the full palette, and 15, 13, 14 with only gap and triple reads.
