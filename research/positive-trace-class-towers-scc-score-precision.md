# Positive trace-class towers: unbounded ambiguity of SCC score precision

Status: proved for every depth and two distinct positive resistance values. No claim that all tournaments share a curl or that the full rooted spectral deck is equal.

## The bridge

The [October session 36 named curl classification](https://github.com/eliottcassidy2000/math/blob/1312d2db2ea0c6b8c1971cb5380c787fcf910576/05-knowledge/results/session36_information_curl_contexts_20261023/lattice/METRIC_CURL_RECOVERY.md) identifies a labelled curl fiber with rotations of the ordered SCC list. [The score-simplex precision theorem](https://github.com/eliottcassidy2000/each-problem/commit/885fbe2a8431082edc673da2affff983b6dbd4f9) puts its nonzero precision at k/(4n²) times the weighted cyclic Laplacian, with edge resistances a_i equal to component sizes. The [binary twelve-gap pair](https://github.com/eliottcassidy2000/each-problem/commit/ab9f22376f9386314850ffcea13716df58b49107) exhibits a two-element non-dihedral trace class. [A forest audit](https://github.com/eliottcassidy2000/each-problem/commit/2f606df8069759687509dfaac609180539c1b9c6) also retains all cyclic separation distance histograms for that pair.

The new result is unbounded multiplicity over *positive* words, with no inverse symbols, and uniformly over every pair of distinct resistance values. It is an explicit positive-word variant of the free-group character mechanism in [Horowitz (1972), §§2–3 and 8](https://www.math.purdue.edu/~eremenko/Pdf/horowitz.pdf). The cited construction uses signed words and distinguishes their special marked syllables; here two positive runs of successively increasing lengths provide a literal cyclic SCC parse. This is not a claim of novelty of character equivalence itself. The archive's [parabolic continuant exact artifact](https://github.com/eliottcassidy2000/math/blob/1312d2db2ea0c6b8c1971cb5380c787fcf910576/04-computation/parabolic_continuant_single_gate_thm3204.py) uses a named tridiagonal chart with unit subdiagonal to force cyclic Smith cokernels; the present observer instead traces an SL2 return matrix and forgets its marked entries. The [integral score–circulation critical group](https://github.com/eliottcassidy2000/math/blob/1312d2db2ea0c6b8c1971cb5380c787fcf910576/research/m3c-integral-score-circulation-critical-group-and-modular-blindness.md) is a distinct modular ambiguity.

## 1. Positive trace-class tower

Start W_0=A. At level i≥1, put m_i=2i−1, n_i=2i. Independently choose either

    W_i = W_(i−1) B^m_i W_(i−1) B^n_i W_(i−1)
    W_i = W_(i−1) B^n_i W_(i−1) B^m_i W_(i−1).

There are exactly 2^d distinct linear words and 2^(d−1) dihedral classes at depth d≥1, all with the same pair of traces tr W_d and tr(W_d B) for **every** A,B in SL2(C). In particular the word lengths and two letter counts are

    k_d=(7·3^d−4d−5)/2,
    #A=3^d, #B=(5·3^d−4d−5)/2.

Proof of common traces: for two SL2 matrices U,V all word traces are polynomials in x=tr U,y=tr V,z=tr UV. Indeed the basis I,U,V,UV is closed under right multiplication by U,V using Cayley–Hamilton and
    VU=−UV+yU+xV+(z−xy)I,
    UVU=zU+V−yI.
This proves the character claim directly without demanding linear independence. Transposition preserves the triple for (U,V), so reversing a two-letter word leaves its trace unchanged. At a single level, with indeterminates U,V, the two displayed outputs are reversals of one another in these indeterminates. Their traces agree, and after appending V the reversed word is cyclically equivalent to the other output followed by V. Consequently the pair of resulting traces depends only on the prior triple and not the choice of m,n order. Induction proves the assertion, including when U,V specialize to reducible or commuting pairs.

Proof of exact dihedral counts: every W_i begins and ends in A. Its two longest maximal B-runs are unique, of lengths 2i−1 and 2i; all runs in W_(i−1) are shorter, and no B runs merge at any joining boundary. On the cyclic word, one oriented gap between these two marked runs is exactly W_(i−1) and the other exactly W_(i−1)W_(i−1). Hence a rotation equivalence identifies which order of lengths was chosen (the short gap direction), and reads the previous linear word from that unique short gap. Induct down to W_0. Reflection toggles precisely every sign choice, since reversing the entire literal word reverses each of its three copies and exchanges the two runs. Thus rotations identify no distinct choices, reflections pair choices with their bitwise complements. The counts follow from k_i=3k_(i−1)+4i−1 and the letter counts.

Example d=2 gives 25 gaps with 9 A's, two non-dihedral classes; d=5 gives 838 gaps and 16 classes. Along this sequence the maximal universal trace-class multiplicity is at least a positive constant times k^(log_3 2). No upper bound is asserted.

## 2. Transfer to actual weighted score covariance

For the cycle with positive edge resistance r_j and conductance w_j=1/r_j, use a potential f_j and incoming flux g_(j−1)=w_(j−1)(f_j−f_(j−1)). An eigenvector of L at lambda obeys g_j=g_(j−1)−lambda f_j, f_(j+1)=f_j+r_j g_j. Thus the step on (f_j,g_(j−1)) is
    T(r_j,lambda)=[[1−lambda r_j,r_j],[-lambda,1]], det=1.
The periodic or twisted boundary with phase exp(i theta) is equivalent to the total matrix M=T(r_(k−1))…T(r_0) having eigenvalue exp(i theta), i.e. tr M=2cos theta. More precisely for k≥3,
    det(lambda I−L_theta)=(-1)^k (tr M−2cos theta)/prod r_j.
One way to see the multiplicity is that the Hermitian matrix has eigenspace dimension at most two by the two-coordinate recurrence. At a double eigenvalue the return matrix is exp(i theta)I, and det(M−exp(i theta)I) vanishes to order at least two. Both polynomials have degree k and the displayed leading coefficient; this proves equality for every real theta (and hence the identity). The displayed product uses reverse word order; reversal invariance of trace makes this immaterial.

Assign A the resistance x, B the resistance y (x,y positive distinct). The tower gives *identical characteristic polynomials at every twist*, because all total traces and resistance products match. For actual SCCs choose any distinct sizes x,y from {1,3,4,5,...}; a directed Hamilton cycle extended arbitrarily to a tournament produces a strong block of every size at least three. The ordinal join in the prescribed order realizes every word. All boards at a fixed depth have the same n=x #A+y #B, so the precision scale k/(4n²) matches. Thus there are 2^(d−1) non-dihedral component-size words with the same covariance spectrum. Their full named cyclic word remains different. This does not claim that different boards have the same *labelled curl*, nor that distinct choices cannot have some other metric coincidence.

## 3. Simultaneous local-moment blindness

Inflate each A to A^t and B to B^t for a positive integer t. This preserves the universal trace identity (substitute A^t,B^t) and multiplies each letter count by t. A cyclic equivalence between inflated nonconstant words must align a run boundary, hence descends to the base words; reflection works likewise.

All tower choices have identical ordered adjacent-pair counts. Indeed AA,AB,BA,BB counts in each linear word are independent of marker order by the recursion: three copies of the previous word, four boundary transitions (two AB and two BA), and m_i+n_i−2 new BB pairs; close by a single AA pair across the cyclic seam. In an inflated cycle every window of length at most t+1 intersects at most one boundary between base-letter blocks, so its entire directed histogram depends only on base single-letter and adjacent-pair frequencies. (Even when the neighboring letters are equal, the base-block boundary still has a defined offset.) The histogram of rooted neighborhoods of this width is therefore common to the full bank.

A diagonal moment (L^j)_vv equals the sum over length-j closed walks rooted at v, including diagonal stays. For even j=2h no walk can see a diagonal beyond distance h−1, since it would need at least 2h travel steps to distance h and back; it sees only the h edges on each side. For odd j=2h+1 it may stay at distance h, requiring the h+1 edges on each side. Thus every joint vector of moments through t is determined by an oriented consecutive edge window of length 2 ceil(t/2)≤t+1. These joint rooted decks are exactly equal for the whole 2^(d−1)-class inflated bank. For fixed d this hides the order through moment depth t, proportional to the gap count k_d t. It is a lower bound on the first differing moment, not an exact threshold or a statement about the full grounded spectra. At variable d it gives simultaneously unbounded multiplicity and unbounded moment depth.

This transfers the general trace character to a finite order-loss obstruction with physically realizable component sizes and controllable local read depth. It neither establishes ordinary Collatz nor Gilbreath.

## 4. Replay

The JS below checks the dihedral counts through depth 5, the two traces at three modular parameter choices (372 exact modular comparisons), and 96 joint moment-deck comparisons at weights 3,1. These checks illustrate the algebraic proof; they do not replace it.

```js
const replay=()=>{
const canon=w=>{let a=w,b=w.split("").reverse().join("");for(let i=1;i<w.length;i++){let x=w.slice(i)+w.slice(0,i),y=b.slice(i)+b.slice(0,i);if(x<a)a=x;if(y<a)a=y}return b<a?b:a};
const mod=x=>((x%1000003)+1000003)%1000003;
function trace(w,x,y,l){let a=1,b=0,c=0,d=1;for(let t of w){let z=t==="A"?x:y;[a,b,c,d]=[mod((1-l*z)*a+z*c),mod((1-l*z)*b+z*d),mod(-l*a+c),mod(-l*b+d)]}return mod(a+d)}
function deck(w,m){let n=w.length,weights=[...w].map(x=>x==="A"?3n:1n),s=[];for(let i=0;i<n;i++){let a=Array(n).fill(0n);a[i]=1n;let vals=[];for(let j=1;j<=m;j++){a=a.map((v,k)=>{const p=(k+n-1)%n,q=(k+1)%n;return (weights[p]+weights[k])*v-weights[p]*a[p]-weights[k]*a[q]});vals.push(a[i].toString())}s.push(vals.join(","))}return s.sort().join(";")}
let bank=["A"],out=[],checks=0;
for(let d=1;d<=5;d++){const m="B".repeat(2*d-1),n="B".repeat(2*d);bank=bank.flatMap(u=>[u+m+u+n+u,u+n+u+m+u]);let k=bank[0].length,c=new Set(bank.map(canon));if(c.size!==2**(d-1))throw Error("dihedral");
for(let [x,y,l]of [[1,3,5],[3,5,17],[11,17,7]]){let v=trace(bank[0],x,y,l),w=trace(bank[0]+"B",x,y,l);for(let u of bank){if(trace(u,x,y,l)!==v||trace(u+"B",x,y,l)!==w)throw Error("trace");checks+=2}}
out.push([d,k,c.size]);}
let mchecks=0, b=["A"],mom=[];
for(let d=1;d<=3;d++){const m="B".repeat(2*d-1),n="B".repeat(2*d);b=b.flatMap(u=>[u+m+u+n+u,u+n+u+m+u]);for(let t=1;t<=6;t++){let words=b.map(u=>[...u].map(a=>a.repeat(t)).join(""));let v=deck(words[0],t);for(let u of words){if(deck(u,t)!==v)throw Error("mom");mchecks++}}mom.push(d)}
const p=["AABABBAABBAB","AABABBABAABB"];for(let t=1;t<=12;t++){let [u,v]=p.map(w=>[...w].map(a=>a.repeat(t)).join(""));if(deck(u,t)!==deck(v,t))throw Error("base moment");mchecks++}
return{out,checks,mchecks}
};
console.log(replay());
```
