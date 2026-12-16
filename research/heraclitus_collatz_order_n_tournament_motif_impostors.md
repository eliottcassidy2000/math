# Growing Collatz tournaments need an address guard: matched motif decks can lie about descent

This merges [the order-as-seed SCC receipt](https://github.com/eliottcassidy2000/math/blob/188128775dca1c7e3ca33f3c23a407429099a98e/05-knowledge/results/collatz_triangle_receipt_tapes_20261209/README.md), [the adaptive framed wedge](https://github.com/eliottcassidy2000/math/blob/5a949b0c6d2362003451c01eef205a83c6a0431c/05-knowledge/results/simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md), and [the pentagonal Moore rail comparison](https://github.com/eliottcassidy2000/math/blob/94af7e68c1dc069ab0f8cd8166984bd8fc9665f4/05-knowledge/results/pentagonal_moore_collatz_tournament_20261209/README.md). The new obstruction concerns what the checks retain, even when the order of the tournament is fixed to the correct integer.

Use shortcut Collatz: E(x)=x/2, O(x)=(3x+1)/2, subject to their actual parity guards. Let a parity word's composed, unguarded affine map be F(x)=(Ax+B)/D with D=2^t and A=3^(number of odd steps).

## Construction A: a marked integer wedge and a single exact guard

For odd table size M=4n+1, the square cell at ((M−1)/2,(M−1)/2) in the signed one-eighth wedge has centered value −n: its input is congruent to −1/2, so its output is 1/4=−n mod M. On the companion M=4n−1 the centered value is +n. Keeping the exact modulus and the named diagonal cell therefore supplies an integer anchor, not just a residue. Put its proposed chronological word in a framed tournament, or in a fixed-order block chart as below. On an ordinary board of order n one may use the size itself as the anchor.

Require the exact root conditions
~~~
A n+B = D y,       1 ≤ y < n.
~~~
The equality already checks **every parity**, provided the three coefficients were composed from the claimed letters. Indeed if the first letter has parity p, then B≡p mod 2 and A is odd, so root divisibility forces n≡p mod 2. Applying the first guarded branch reduces the divisibility problem to the tail and proves the claim inductively. This is a convenient fast verifier for the finite marked word. It is not a proof that such a word exists for each n.

One can merge word segments with triangle checks: if L precedes R, the parent signature must be (A_R A_L,D_R D_L,A_R B_L+B_R D_L). A pentagon made only by rebracketing the same merges checks associativity, and still cannot replace the root guard. A finite family of actual descending receipts yields a genuine induction wherever it covers all start addresses; the open requirement is well-founded coverage of all ordinary positive addresses, not more board capacity.

## Construction B: exact matching of every bounded motif and many modular checks

**Theorem.** Fix any motif depth k≥1, any prefix length s, any local-window width q, and any odd modulus M (or the lcm of finitely many odd clocks). There are two equal-length parity words that share the first s bits, have identical counts of every scattered subword of length up to k and every contiguous subword of length up to q, and have identical modular values at every named macro boundary from the same starting residue modulo M. One word has slope at least one at every nonempty prefix and cannot give a strict descent for *any* valid positive start. The other has a contracting prefix and gives a strict descent for every sufficiently large start in its legal class. Both classes can match any prescribed starting residue modulo M.

Write M=3^e M0, with M0 prime to 3. Let l be a common multiple of the orders of multiplication by 3/2 and 1/2 modulo M0 (use 1 if M0=1). Use a common opening 1^s and two macros of the same length T:
~~~
U=1^T,            V=1^b 0^z 1^c,          T=b+z+c .
~~~
Choose b≥q a multiple of l. Choose z a sufficiently large multiple of l so that the prefix 1^(s+b)0^z contracts. Finally choose c≥max(q,e) a sufficiently large multiple of l so that V's total slope is at least one and the initial U can pay for every negative excursion inside V. This is possible because increasing c also lengthens U. Modulo M0 every run is an identity: O has fixed point −1 and linear coefficient 3/2, and E has fixed point zero. Modulo 3^e both complete macros are the constant −1 because they end in at least e odd steps. Thus U and V have identical affine maps modulo M, and equal lengths make the checkpoints exactly aligned. All boundary residue readings of the two growing witnesses agree, including any fixed table view determined by those residues. This does not assert agreement at every intermediate step or in a table whose exact modulus is tied to the *new* integer there.

Set A0=U, B0=V and recursively A_(j+1)=A_j B_j, B_(j+1)=B_j A_j. Use 1^s A_k and 1^s B_k. The first begins with U and can never have a contracting prefix: after U every later macro is noncontracting overall and each V costs at most the initial cushion. The second begins with V and contracts within its first zero-run. The constant terms in ordinary positive Collatz are nonnegative, so the first word cannot descend. The contraction on the second carries a fixed finite additive term and hence gives actual descent for all sufficiently large positive seeds realizing it. Each word is realized on exactly one class mod 2^t; the CRT gives infinitely many starts of either type at any one specified odd residue.

There is a variant with residue-decorated motifs too. Enlarge the common opening, if necessary, to at least e odd steps, preserving every requested prefix bit. Then choose b,z,c as above. Every macro starts at the same residue: the common macro map is the identity on the M0 coordinate and constant −1 on the 3^e coordinate, which the opening has reached. For each macro type, its entire intermediate modular trace is now a fixed decoration. Substituting fixed decorated blocks into the scattered-subword expansion proves equality of all the bounded decorated motif decks as well, not merely equality at the checkpoints. The full indexed modular trace is not claimed equal.

To count scattered subwords, send each letter a to 1+X_a in the noncommutative word algebra. Each coefficient counts occurrences as an ordered subsequence. If the two products differ only in degree ≥j+1, their two orders of composition differ only in degree ≥j+2: write the commutator as [difference,second product −1]. Start at j=0. The common prefix does not change the order of agreement. The contiguous counts agree because both words have the same numbers of U and V, and each window crossing macro boundaries of width ≤q only sees ones around the joint (the common prefix is also all ones). The simple substitution into tournaments is to use an ordered sum of triple gadgets: a transitive triple for 0, a directed triangle for 1, and all edges from earlier gadgets to later ones. Any induced subgraph with at most k vertices meets at most k gadgets, and the number of realizations of its ordered selected types is a linear combination of the corresponding scattered-subword counts. This proves equality of every induced tournament motif count through k, also with fixed internal-role marks.

**Same literal tournament order.** Choose an arbitrarily large n whose *true* trajectory starts in the no-descent class; insist n≥3t. At order n append the same n−3t singleton padding to both proposed word boards. They have the same motif counts, order, framed prefix, and their proposed odd-modulus boundary checks agree with the true word. The second proposed word is an *invalid receipt for n* although it is a valid descending receipt for infinitely many other starts. The exact guard in Construction A rejects it: the two parity words differ, so their legal dyadic classes differ. Thus order n and all the indicated small checks cannot distinguish the true and counterfeit tapes. An unrestricted verifier that recomputes T from n can, of course, distinguish them.

## What triangles and pentagons actually change

For the finer typed projection, mark one vertex in each triple with its parity and keep the transitive chronological tournament on those signal vertices. A size-j typed ordered motif there is exactly a scattered j-letter word. The construction has *first* separation at size k+1 in this projection: if U has length T and V contains z zeros, the coefficient difference for 01^k is
~~~
−T z · (2T−z)^(k−1) · 2^((k−1)(k−2)/2).
~~~
For k=1 this comes from the commutator of the degree-one parts. At each later stage that particular coefficient is multiplied by 2^(j−1)(2T−z), the total coefficient of 1 in the common degree-one part at stage j. The other commutator term cannot contribute: it would require a difference coefficient for a word made only of ones, and those coefficients agree. A common opening of ones does not change the first differing degree. Thus one can hide from triangular-size checks yet expose a specific pentagon-size typed check (k=4), or hide even from all checks of size five (k=5). “Pentagon-size” here is a number of named observations, not an assertion that a directed 5-cycle occurs in the transitive projection.

For the literal graphs, C3 and C5 are both degree-two Moore cycles. Each has a two-edge cut, so with a single bad report and no physical rereads a cut word of weight two is confusable with the zero word. The Petersen spoke/contraction model supplies independent pentagram chords, rather than merely increasing the rim from three to five. In the integer certificate, the new comparison that plays this role is the dyadic address binding at the root. The graph analogy does not prove that a descending receipt exists.

## Exact replay

A concrete common clock is M=45; take s=3, U=1^22, V=1^4 0^8 1^10. Both macro maps are 9x+20 modulo 45. The length-355 pair at k=4 gives actual first descent at shortcut 12 on the second seed and none in the displayed horizon on the first. Extending to k=5 gives length 707 with the same distinction. The code checks the exact observed word on each respective seed, all deck coefficients up to k, and the exact modular signatures. Its no-descent horizon is finite; the theorem does not assert a non-descending positive Collatz orbit.

~~~js
function runTest(k){
const M=45n,s=3,U="1".repeat(22),V="1".repeat(4)+"0".repeat(8)+"1".repeat(10);
let a=U,b=V;for(let j=0;j<k;j++)[a,b]=[a+b,b+a];a="1".repeat(s)+a;b="1".repeat(s)+b;
const get=w=>{let A=1n,B=0n,D=1n,r=0n,u=0n;for(const c of w){let x=BigInt(c),g=x?3n:1n,delta=x^(u&1n);r+=delta*D;u=(g*(u+delta*A)+x)/2n;B=g*B+x*D;A*=g;D*=2n;}return {A,B,D,r,u};};
const mod=(a,m)=>(a%m+m)%m;function seed(w){const {r,D}=get(w);let x=r;while(x<3*w.length+20 || mod(x,M)!==7n)x+=D;return x;};
function check(w,x){let n=x,i=0,first=0,running=false;for(const c of w){if((x&1n)!==BigInt(c))throw Error("parity");x=(c==="0"?x:3n*x+1n)/2n;i++;if(!first&&x<n)first=i;}return first;}
function deck(w,q){const f=new Map([["",1n]]);for(const c of w)for(const [str,n] of [...f])if(str.length<q)f.set(str+c,(f.get(str+c)??0n)+n);return f;};
const A=get(a),B=get(b),x=seed(a),y=seed(b),fa=deck(a,k+1),fb=deck(b,k+1);const d="0"+"1".repeat(k);for(const [w,j] of fa)if(w.length<=k&&j!==fb.get(w))throw Error("deck");if(fa.get(d)===fb.get(d))throw Error("no separation");if(mod(A.B-B.B,M))throw Error("residue");
return {k,len:a.length,plus:check(a,x),minus:check(b,y),pivot:d,difference:String(fa.get(d)-fb.get(d)),macro:[mod(get(U).A,M),mod(get(U).B,M)].map(String),nDigits:String(x).length};
}
for(let k=1;k<=5;k++){
 const r=runTest(k);
 if(r.plus!==0||r.minus!==12||String(r.macro)!=="9,20")throw r;
 console.log(r);
}
~~~

[The parallel marked-motif construction](https://github.com/eliottcassidy2000/abstract-structures/blob/a3bd19515c7b4182e19b2d8386005df5ab41d879/concepts/guarded-computation/collatz-marked-tournament-motif-blindness-and-composable-wedge.md) separately gives exact threshold gluing for genuine packets. The additional points here are equal-length aligned odd-CRT checkpoints, same literal order with a counterfeit tape, the first typed separating size, and a single exact divisibility guard for the anchored word.

The scattered-subword expansion uses the same type of equivalence as the [Thue–Morse k-binomial analysis](https://orbi.uliege.be/bitstream/2268/238607/1/binomialDLT.pdf); the Collatz realization and ordered tournament lift are proved here.
