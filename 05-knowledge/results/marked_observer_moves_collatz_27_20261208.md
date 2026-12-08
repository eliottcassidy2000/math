# Three ways an observer loses the move

December 8, 2026. A sideways pass from the four-vertex board, through a signed Collatz cube, to direction probes and divisor records. The common move is to **compare two completions before taking a quotient**, then record the compensation for changing the representative.

## 1. The four-vertex atom works without shifting the cut

Fix an anchor d, gauge the tournament so every other vertex points to d, and hold the list L of remaining vertices fixed. For the three distinct non-anchor sites a,b,c compare the two ordered spanning paths
\[
 P=(a,b,c,d,L),\qquad Q=(b,c,a,d,L).
\]
Each spanning path has exactly one cut making it legal (propagate signs along its edges), so an unshifted indexed second moment is either zero or \(2^{1-n}\). It is positive precisely if
\[
 c\to a \quad\text{and}\quad a_{ab}=a_{bc}
\]
in the d-gauge. Indeed, the common arcs \(c\to d\) and \(a\to d\) anchor a and c to the same sign as d. The first missing arc is then the original \(c\to a\); the two conditions on b can both be satisfied just when their signs agree. The rest of the common tail always extends uniquely.

Of the six ordered readings on \(\{a,b,c\}\), exactly **one** succeeds for a transitive triple, specifying the reversed order of its three sites. Exactly **three** succeed for a cyclic triple, specifying its oriented cyclic order. Thus there are six singleton signatures and two triple signatures, all distinct. Fix one more site b and test just the triangles \(\{a,b,c\}\): at most \(6\binom{n-2}{2}\) unshifted binary readings reconstruct every relative arrow, for \(n\ge4\). This adds a constant-size probe to the earlier [shifted-prefix and full-cycle packet](spanning_switch_second_moment_geometry_20261205/README.md) methods. Full-length unshifted periodic packets can lose converse at even order; these short-prefix probes do not. Given a named Hamiltonian spine, find its unique repairing cut to recover the original representative, not just its switching class.

A second four-site reading really has **five** classes of addresses: hold d last and assign each of the six permutations of a,b,c its unique repairing cut. Any two that differ by a transposition require opposite directions of some common edge. Within either cyclic rotation packet, repeated repair cuts are exactly the positive comparisons above. If the d-gauged triple is transitive the six presentations occupy \(2+1+1+1+1\) fibers; if cyclic, \(3+1+1+1\). The five-address case is a different numerical shadow of the four-site atom; it is not a third equivariant fold. The five addresses here are **cut classes of six presentations**, not five tournament isomorphism classes or the five strong tilings of the fixed spine. That distinction suggests treating “same orbit, same repair, same actual board” as genuinely three different relations.

The mechanism is the one in [marked bar transports](goldfeld_clutching_marked_bar_20261205/README.md) and [Chair44 boundary retention](chair_marked_cusp_splice_20261205/README.md): compare at a common port, with signs still attached. It is a discrete first-return test, not a model of independent physical seam couplings.

## 2. The Collatz mixed term reverses sign when the addresses become real

Use shortcut branches \(E(x)=x/2,\ O_\pm(x)=(3x\pm1)/2\). A word \(w\) of length k with m odd letters has affine rule \((3^m x\pm C_w)/2^k\), where \(C_w=\sum_{j=1}^m 3^{m-j}2^{i_j}\) and \(i_j\) is the zero-based position of odd letter j. Its unique legal residue \(r_\pm\) satisfies \(0\le r_\pm<2^k\); each extra parity fixes one bit of the input (the preceding slope numerator is odd). Write \(y_\pm=T_\pm^k(r_\pm)\). Then the **legal** family outputs are \(y_\pm+3^m t\) at inputs \(r_\pm+2^k t\). This is the residue-word principle from [Terras](https://matwbn.icm.edu.pl/ksiazki/aa/aa30/aa3034.pdf).

With two free letters and fixed word W between them, the formal mixed response for \(3x+1\), evaluated at a shared x, is \(a_W(x+1/2)\), up to the outer affine prefix/suffix. Proof: use affine homogeneous matrices and \(D=M_O-M_E=\left(\begin{smallmatrix}1&1/2\\0&0\end{smallmatrix}\right)\). The mixed response is \(DM_WD=a_W D\). Any number of free letters gives the same product of intervening slopes. Even at one free letter, however, a shared positive integer x is not legal for both settings.

Now keep the middle letter even in a three-letter word, and use the first and third letters as the two contacts.

| Word | \(r_+\) | \(y_+\) | \(r_-\) | \(y_-\) |
|---|---:|---:|---:|---:|
| EEE | 0 | 0 | 0 | 0 |
| OEE | 5 | 2 | 3 | 1 |
| EEO | 4 | 2 | 4 | 1 |
| OEO | 1 | 2 | 7 | 7 |

At equal cylinder depth t the legal mixed responses (11−10−01+00) are **\(4t-2\)** and **\(4t+5\)**. The origin in the all-even cylinder is only a coordinate convention; at t=0 the reflected sign discrepancy holds for the constants, and taking t≥1 makes every start positive, with the plus discrepancy changing sign between the origin chart and the first positive common translate. Alternatively one can use the least positive representative in each cylinder: replace just the EEE origin by 8 and its endpoint by 1; the constants are then **−1 and +6**, genuinely opposite at four positive starts. The formal response on a shared nonnegative input cannot detect the negative legal plus coefficient.

The old negative/positive ghost reflection explains every discrepancy: \(T_-(x)=-T_+(-x)\), so \(r_-=-r_+\) modulo \(2^k\) and
\[
 y_++y_-=3^m[\,r_+\ne0\,].
\]
For two free letters and b forced odd ones, the mixed constant terms sum to \(4\cdot3^b\) unless the all-even word is in the square, in which case the least-nonnegative chart charges a **one-unit correction** and gives 3. This is a genuine hidden-origin contribution, like a port that disappears in the quotient and reappears on return. It gives a sharp reason the old \(27,6,6,2\) mixed-readout idea has to keep legal indices as well as weights. Related archive moves: the [coin shell](../../06-writeups/amm12592-solution.tex) retains both address deadline and bias weight; [Ford/Ferrers](ford_farey_ferrers_harmonic_eleven_20261208.md) retains denominator mass under reduction; the [Vitali atoms](../../07-reflections/seventeen-vitali-atoms.md) retain the choice and its +1 obstruction, not merely the quotient. None permits replacing a legal mixed term by a formal product.

There is also a classical-style rank-and-arrangement split. Interchanging adjacent EO and OE preserves m and k and changes the numerator by exactly \(2^i3^{m_{\rm after}}\) in absolute value at position i, with EO giving the larger carry. This is a weighted Ferrers-box move on the lattice path of odd and even letters. Bubble all odd letters to the front or back: the sharp carry interval over the binomial layer is
\[
 3^m-2^m \ \le C_w\le\ 2^{k-m}(3^m-2^m).
\]
Each pair of distinct words in that layer has carry difference of exact 2-adic order equal to the first differing position. One can therefore keep both a lattice-path shape and its 2-adic address; a local unit swap is not an arbitrary permutation of the weights.

**At 27:** the first shortcut prefix whose slope drops below one is step 59, with 37 odd letters and 22 even letters. It maps \(27\to23\); the carry is \(23\cdot2^{59}-27\cdot3^{37}\) and the formal descent threshold is about 8.7253. The entire cylinder \(27+2^{59}t\), \(t\ge0\), first drops at step 59 and lands at \(23+3^{37}t\). This strengthens the interpretation of 27 as an unusually late boundary crossing on an actual two-counter stair, independent of the 27 vertices at Berggren depth three. The staircase records the order of operations, not two literal spatial coordinates of the Collatz orbit. A proof would need eventual descent for the remaining legal staircases, not only matched slopes.

## 3. Move the viewpoint, not the planar direction

The planar homogeneous-quartic Hessian defect Q is a binary quartic. Five distinct directions suffice, but the marks need not move apart: on the three old directions \([1:0],[1:1],[0:1]\), keep the three values and add the two first derivatives in local charts \(Q(1,t),Q(t,1)\) at t=0. These are five independent linear functionals: their simultaneous vanishing forces \((xy)^2(x-y)\) to divide Q, impossible for a nonzero quartic. For the symmetric sector \(Q(x,y)=Q(y,x)\), only **one** derivative is needed at one outside mark, because the other is its mirror. In coordinates the general test reads the four outer coefficients directly and uses the middle value to recover the coefficient of \(x^2y^2\). This is a 3→5 increase in **multiplicity**, and exactly the 3-dimensional versus 5-dimensional invariant/full quartic space, not just “sample two more slopes.” A marked half-edge in the old circuit work suggests a derivative because it asks which *nearby* probe changes while the common value stays fixed. This only closes that homogeneous shear test, not the mixed-degree planar Jacobian conjecture.

For planar coloring, the analogous move is to keep the rotation of the palette. On \(\mathbf F_p\), \(p\equiv1\bmod6\), use the triangular-lattice quotient with neighbor steps \(U=\langle u\rangle\) of order six. In the orbit \(U\), there is an internal shift-one edge (\(u-1=u^2\)); in \( (u^2-1)^{-1}U\) there is a shift-two edge; in \((u^3-1)^{-1}U\) a shift-three edge. These constraints hold even if some of the cosets coincide. Any equivariant coloring must allocate a fixed color at 0; the shift-two orbit requires a palette cycle of length 3 or 6 and the shift-three orbit one of length 2 or 6. Hence **every such quotient needs at least six equivariant colors**. This is only a lower bound in general; the marked phases on different orbits still have to be compatible.

The older modulus 19 is not alone. At modulus 37 take \(u=11\). Representatives \(1,2,3,5,6,9\) can be colored \(0,1,0,3,5,4\) with palette action \((012)(34)(5)\), color 5 at zero; verify against six neighbor steps at each representative and translate by rotation. At 19 take \(u=8\), representatives \(1,2,4\), colors \(0,1,3\). Ordinary chromatic numbers at 19 and 37 are both 5 by the finite replay below. In contrast p=31 has ordinary chromatic number 4 and still needs six equivariant colors. This extends the old modulus-19 observation and separates the stronger *symmetry* obstruction from an ordinary five-color obstruction. These are quotient contacts, not proof that six or seven is forced by the actual Euclidean unit-distance graph.

## 4. The record split is a disagreement on which exchange pays

Sweep a labeled exponent box by exchanging one 2 for one 3:
\[
 n=2^a3^b u\mapsto (3/2)n,\qquad (u,6)=1,\ a\ge1.
\]
The new divisor count is larger precisely when \(a>b+1\). The new abundancy is larger precisely when \(2^{a+2}>3^{b+2}+1\): the loss in the 2-factor is \(1/(2^{a+1}-1)\), and the gain in the 3-factor is \(2/(3^{b+2}-3)\). Compare the ratios, not their rounded logs. On the least divisor-increasing diagonal \(a=b+2\), both observers approve at b=0,1 and first disagree at **b=2**; disagreement persists since \(3/2>1\). The first box on this diagonal with the primes 5 and 7 both present to exponent one is \(2^4 3^2 5 7=5040\). So the 19th common record sits *exactly* at the first possibility of this 2↔3 exchange separating the two objectives. The exchange sends it to 7560, raising divisor count 60→64 but multiplying abundancy by \(400/403\). This explains a local cause of the fork; it does not itself prove the global order of records or identify why a particular historical table omitted an entry.

General prime exchange p→q with exponents a,b has the same divisor criterion and the abundancy test
\[
 (q-1)(p^{a+1}-p)>(p-1)(q^{b+2}-q).
\]
This supplies a sharp sign test to import from the old Ferrers, Cullen/Woodall, and \(p^2qr\) divisor-frontier work: move one box, not the entire number. It also pairs cleanly with Collatz in the other direction: the same step \(3/2\) counts an exchange of two prime capacities for divisor records, whereas the Collatz dynamics adds a carry after exchanging those capacities. The carry is precisely why the two slope comparisons do not imply each other.

## Replay

~~~js
const ok = x => { if (!x) throw Error("certificate failed"); };
const T = (x, sign=1) => x%2 ? (3*x+sign)/2 : x/2;
for (const [word, rp, yp, rm, ym] of [["000",0,0,0,0],["100",5,2,3,1],["001",4,2,4,1],["101",1,2,7,7]]) {
  for (const [r,y,s] of [[rp,yp,1],[rm,ym,-1]]) {
    let x=r; for(const bit of word) {ok(String(x%2)===bit);x=T(x,s);}
    ok(x===y);
  }
}
let x=27,m=0;
for(let k=1;k<=59;k++){m+=x%2;x=T(x);ok((3n**BigInt(m)<2n**BigInt(k))===(k===59));}
ok(m===37&&x===23);
for(const [p,u,reps,cols,ordinary] of [
 [19,8,[1,2,4],[0,1,3],5],
 [37,11,[1,2,3,5,6,9],[0,1,0,3,5,4],5],
 [31,6,[1,2,3,4,8],[0,1,3,4,0],4]
]){
 const U=[1], pal=[1,2,0,4,3,5];
 while(U.length<6)U.push(U.at(-1)*u%p);
 const adj=Array.from({length:p},(_,v)=>U.map(t=>(v+t)%p));
 const g=Array(p).fill(-1);g[0]=5;
 reps.forEach((r,i)=>{let k=cols[i];for(const b of U){const v=r*b%p;ok(g[v]<0);g[v]=k;k=pal[k];}});
 ok(g.every((c,i)=>c>=0&&adj[i].every(j=>g[j]!==c)));
 const c=Array(p).fill(-1);
 function search(K,left=p,used=0){
   if(left===0)return true;
   let v=-1,S;
   for(let i=0;i<p;i++)if(c[i]<0){const R=new Set(adj[i].map(j=>c[j]).filter(j=>j>=0));if(v<0||R.size>S.size){v=i;S=R;}}
   for(let j=0;j<Math.min(used+1,K);j++)if(!S.has(j)){c[v]=j;const r=search(K,left-1,Math.max(used,j+1));c[v]=-1;if(r)return true;}
   return false;
 }
 ok(search(ordinary)&&!search(ordinary-1));
}
~~~
