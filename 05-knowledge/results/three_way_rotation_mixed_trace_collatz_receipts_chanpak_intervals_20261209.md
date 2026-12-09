# Rotating three problems: keep the mixed comparison before taking the quotient

**PROVED:** a sharp rank-length criterion for common integral lattices under arbitrary families of rank-one unipotents (finite families, and a local split-pair refinement); complete cross-odd-count Collatz receipts on bulk cylinders under the original time cap; exact growing arithmetic progressions of Hamilton-path counts in strong Chan–Pak constructions. **FINITE-EXACT:** the first new Collatz cylinder and the count through time 18. **OPEN:** absolute shtukas, Collatz, and Chan–Pak. These three results transfer a method, not an implication between conjectures.

Inheritance: [Kummer overlap](absolute_shtuka_kummer_torsor_overlap_20261209.md), [same-frame height obstruction](absolute_shtuka_ray_mark_height_20261209/README.md), [integral Tate test](elliptic_integral_comparison_tate_isogeny_20261209.md), [3+1 parent/deficiency law](ternary_parent_deficiency_shells_matrix_trijection_20261209.md), [Collatz same-odd receipts](collatz_bulk_descent_receipts_square_spine_height_code_20261209.md), [marked Collatz area](collatz_same_seed_area_unit_contacts_20261209.md), [two-ended Chan–Pak seam](chanpak_cube_two_ended_seam_20261209/README.md), and [overlapping Moore rails](chanpak_overlapping_moore_cycle_rails_20261209.md).

## 1. Arithmetic first pass: two separate unipotents versus one integral frame

Take \(U=I+aE_{12}\) and \(V=I+bE_{21}\), with \(ab\ne0\). Both separate traces are 2, but their mixed trace is
\[
             \operatorname{tr}(UV)-2=ab .
\]
In the [lattice model of the Bruhat–Tits tree](https://math.dartmouth.edu/~trs/research-papers/gln_representations-brs.pdf), put \(A=v_p(a),B=v_p(b)\) (these can be negative). The common stable lattice classes form an **exact closed ball** of radius \(s/2\), where \(s=A+B=v_p(ab)\), centered at the midpoint of the segment \([-B,A]\) in the standard apartment. The set is empty for \(s<0\). Thus the mixed trace measures the entire possible diameter of the integral comparison, not just whether it exists.

**Proof.** At apartment vertex \(h\) use basis \((p^h e_1,e_2)\). Stability requires \(h\le A\) and \(h\ge-B\). At distance \(d>0\) off the apartment with projection \(h\), use the basis with columns \((p^d,0),(u,1)\) relative to that apartment basis, \(u\) a unit. These give the branches other than the two apartment directions, since the residue line is neither coordinate line. In the new basis the upper off-diagonal entry of the first nilpotent is \(ap^{-h-d}\). For the other nilpotent conjugation gives
\[
 bp^h\begin{pmatrix}-u&-u^2/p^d\\p^d&u\end{pmatrix}.
\]
Hence exactly \(d\le\min(A-h,B+h)\). This is the stated ball condition. The stable sets contain both apartment endpoints, proving the diameter. The number of classes is \(1+(p+1)(p^r-1)/(p-1)\) for \(s=2r\); for \(s=2r+1\) it is \(2\sum_{j=0}^r p^j\), by cutting at the central edge. At \(p=3\) this is an actual four-regular integral comparison tree, with one parent and three children away from the root, not a tiling count transported by analogy.

Over \(\mathbb Q\), a global invariant lattice exists iff \(ab\in\mathbb Z\). When it exists, the local choices glue by taking the intersection inside \(\mathbb Q^2\) (all but finitely many are standard). Local homothety classes determine the resulting global class up to rational scale: the finitely supported scale valuations are realized by a single rational number. In this two-direction sector the total ambiguity budget is exactly \(\sum_p s_p\log p=\log|ab|\). It cannot be increased while keeping the nonzero mixed trace fixed. A single retained direction does not give this bound. These are integral **coefficient** models in a prescribed rational representation, not constructions of Frobenius descent or Hodge metrics on [Scholze's Gestalt](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85).

## 2. Collatz first pass: broaden the reader without multiplying the table

Use shortcut \(T\), word \(w\) of time \(t\) and \(o\) odd steps, carry \(C_w\), and output key \(c=2^{-t}C_w\bmod3^o\). Restrict to \(x\ge2^t\) in its legal cylinder and let \(z=T^t(x)\). For **each** \(0\le j\le o\), ask the existing compiled table for the earliest word \(v\) with key \((j,c\bmod3^j)\), breaking ties by largest \(C_v\). If it exists at time \(l\le t\), test the actual inverse
\[
                    y_v(z)=(2^l z-C_v)/3^j .
\]
This finite list is complete for existence of a smaller positive seed reaching \(z\) in at most \(t\) steps, including candidates with more odd steps than the original.

For the low-count half, all candidates under the same key have positive inverse here: \(C_v/2^l<3^j/4\) for positive odd count, as in the prior receipt bound, and \(z\ge3^o\). When lengths differ by at least one, the saving in \(2^l z\) exceeds the entire possible carry difference, so the earliest maximizes the saving, and at equal length the tie-break minimizes the inverse. For the high-count half, take any legal competitor with more than \(o\) odds. Drop its prefix up to the suffix containing just its last \(o\) odd steps. The suffix alone realizes the same output key at a strictly earlier time. That earlier same-count table entry is sufficient on the original bulk cylinder, even if the discarded prefix knew extra \(3\)-adic information. For \(o=0\) use the empty suffix. This is why increasing the odd cap beyond \(o\) adds no bulk certificates with this time budget.

For a **whole-cylinder** certificate at a strictly lower odd count \(j<o\), check two inequalities: \(2^l 3^o<2^t 3^j\) and \(y_v(z)<x\) at the first bulk input. The displacement then only improves with the cylinder parameter. Equality of slopes at different odd counts is impossible. If the slope points the other way, a first-point success is not a bulk proof.

First new coefficient-surviving word (no same-odd receipt at its time), in chronological bit order, is \(110111100\):
\[
 411+512k \xrightarrow{9} 587+729k,\qquad
 391+486k \xrightarrow{1} 587+729k .
\]
The smaller input differs by \(20+26k\). All prefix slopes of the first word are at least 1. The proof covers \(k\ge0\) for this witness, including a point outside the compiler's general bulk guarantee. At time 18, among 7495 coefficient-surviving words, 1391 have an old same-odd certificate and **1504 further** words are certified over their full bulk cylinder by a lower odd count (finite exact replay below).

## 3. Tournament pass: retain the mixed path split, then solve the digit sumset

Form an ordered deletion \(D=B_1\oplus\cdots\oplus B_m\) of vertex-transitive tournaments and add one apex with exactly two out-contacts in each block. For internal apex paths record the ordered pair of endpoints of the two covering paths in \(D\). Moving a two-element out-set \(X_i=\{u,v\}\) within its own block leaves the one-sided terms unchanged. Terms with endpoints in distinct blocks are constant on the two chosen endpoints by independent transitivity of those blocks. For endpoints both in \(B_i\), every earlier block belongs wholly to the first path, every later block wholly to the second. Thus the only variable term is
\[
 H_{\!*}-\sum_{i=1}^m \frac{K}{h_i}\, W_i(X_i),\qquad
 h_i=H(B_i),\quad K=\prod_i h_i,\quad
 W_i(X_i)=C^{(i)}_{uv}+C^{(i)}_{vu},
\]
where \(C^{(i)}_{uv}\) counts ordered nonempty path pairs covering the block with first endpoint \(u\), second start \(v\). Here \(H_{\!*}\) is independent of the chosen sites. There is no independence assumption about unmarked Hamilton paths; independence holds only for this *responsive term*. The full tournament is strong: one can go from the last block back to the first via the apex (each block is strong, and there are both in- and out-contacts).

On the cyclic seven-tournament with forward differences \(1,2,3\), \(h=175\), the two-slot count allowing an empty slot is \(l=1988\), and \(W\) at distances \(1,2,3\) is \(82,84,68\). Therefore each seven-block contributes independently an offset \(2K/175\) times a digit in \(\{0,1,8\}\), measured from the baseline with distance 2. The corresponding five-block with differences \(1,2\) has \(h=15,\ l=120,\ W=10,8\), so it contributes \(2K/15\) times a digit in \(\{0,1\}\). The constants are directly reproducible by subset recurrence, not guessed from H alone.

For \(k\) seven-blocks the sums of \(\{0,1,8\}\) give exactly the union of intervals \([8j,k+7j]\), \(0\le j\le k\). For \(k\ge6\) the initial filled interval is exactly \([0,8k-42]\). Thus for each \(k\) there are \(8k-41\) consecutive slots in a strong-tournament arithmetic progression of spacing \(2\cdot175^{k-1}\). Add \(\ell\ge2\) five-blocks and put \(K=175^k15^\ell,\ g=K/525\). Normalize the offsets by \(2g\); the weights become 3 and 35. With \(k\ge10,\ A_0=8k-42\), this guarantees every offset
\[
                        68\le t\le3 A_0+35\ell-68
\]
from the baseline, in units \(2g\). Indeed use \(t=3i+35j\) with \(0\le i\le A_0,\ 0\le j\le\ell\). The smallest feasible residue of \(j\bmod3\) is at most 2, giving \(i\ge0\) because \(t\ge68\). If \(i>A_0\), increasing \(j\) by 3 decreases \(i\) by 35 and cannot skip the interval since \(A_0\ge34\); the upper bound on \(t\) ensures the largest \(j\) of this residue at most \(\ell\) has \(i\le A_0\) (use divisibility by 3 at the endpoint). This is a conductor calculation **on a lattice**, not cofiniteness in all odd integers.

The baseline is explicit if needed. Let \(d=2\), \(n_i=|B_i|\), \(l_i\) as above, \(r_i=(l_i-2h_i)/n_i\). For the two one-sided cases add \(dK/n_1+(n_m-d)K/n_m\). For same-block endpoints add \(\sum_i(K/h_i)(d r_i-W_i)\). Endpoints in the ordered distinct blocks \(i<j\) are impossible unless \(j=i+1\), in which case add \(K(n_i-d)d/(n_i n_j)\). For a first-path endpoint in block \(i>j\), with the other path starting in \(j\), add
\[
 \frac{d(l_j-h_j)}{n_j}\frac{(n_i-d)(l_i-h_i)}{n_i}
 \prod_{j<b<i}l_b\prod_{b<j\,\text{ or }\,b>i}h_b .
\]
These factors result by splitting only the intervening blocks, with the marked nonempty end-slots at \(j,i\). The first seven-block alone has baseline 559, and two have 842085. The growth mechanism amplifies and then mixes the contact differences; it does not preserve unit spacing across many independent nontransitive blocks. Compare the [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf).

A useful structural check: a fixed tournament template with a single module replaced by arbitrary \(X\) has count \(\sum_{k} c_k P^{\rm ord}_k(X)\), where \(P^{\rm ord}_k\) is the ordered nonempty \(k\)-path-cover count. Collapse each maximal run through \(X\) in a Hamilton path of the large tournament: the compressed order of outside vertices and \(k\) distinguished runs is counted by \(c_k\ge0\), independently of the actual covers. On transitive \(X\) of size \(n\) the \(k\)-th component equals \(k!S(n,k)\) and \(H(X)=1\). Thus a universal affine lift \(H\mapsto aH+b\) on all nonempty \(X\) must have \(c_k=0\) for \(k\ge2\). Its count is pure multiplication by \(c_1\); varying \(H(X)\) then forces \(b=0\). This explains why the repair uses protected *internal* contacts rather than scalar substitution.

## 4. Second arithmetic pass: the right comparison can require a whole directed cycle

The pair-trace idea can be extended exactly, with no assumption that the directions are coordinate lines. Let \(K\) be a discretely valued field, \(\mathcal O\) its valuation ring, \(d=\dim W\), and \(N_i=u_i\lambda_i\) a finite family of rank-one nilpotent endomorphisms of \(W\) (zero generators may be omitted). There is one \(\mathcal O\)-lattice stable under all \(I+N_i\) **iff**
\[
 \boxed{\quad
   \operatorname{tr}(N_{i_1}\cdots N_{i_k})\in\mathcal O
   \quad\text{for every directed simple word of length }k\le d .
 \quad}
\]
A simple word uses distinct indices. This is a rank bound on the length of the *decisive relation*, not an assumption of pairwise checking.

**Cycle-to-lattice.** Put \(A_{ij}=\lambda_i(u_j)\). The cyclic mixed trace is the product of the \(A_{ij}\) along the cycle. Invariance implies integrality of every mixed trace. Conversely if every cycle has nonnegative total weight \(v(A_{ij})\) (omit zeros), solve
\[
           h_i\le h_j+v(A_{ij}) .
\]
Use shortest paths from a new zero-cost source, in the weighted comparison graph with edges from \(j\) to \(i\). The integer \(h_i\) then give a stable lattice on the span of the \(u_i\), generated by the \(\pi^{h_i}u_i\). Complete it with sufficiently divisible vectors in a complementary basis; their images under all \(N_i\) land in the span lattice. Stability under \(I+N_i\) and its inverse \(I-N_i\) follows.

**Why testing to dimension \(d\) suffices.** If a negative cycle exists, let \(\nu<0\) be the least cycle mean. Subtract \(\nu\) from every finite weight and solve the same potential inequalities over the rationals. In adjusted weights every edge has weight at least \(\nu\) and every edge of a minimum-mean cycle has equality. Choose a shortest directed cycle in the equality graph. On its index set, no other equality edge can exist: it would make a shorter directed cycle. Thus the corresponding principal minor of \(A\) has a **unique least-valuation term**, the cycle permutation, and is nonzero. Potentials cancel in each determinant product. Since \(A\) factors through \(W\), its rank is at most \(d\), so the negative cycle has length at most \(d\). This argument also handles repeated cycles by simple cycle decomposition. Over \(\mathbb Q\) the simultaneous global criterion is that all these traces are rational integers: solve locally at the finitely many nonstandard primes, then intersect the lattices.

**Sharp counterexample to pairwise gluing in rank three.** Use \(N_1=p^{-1}E_{12},N_2=p^{-1}E_{23},N_3=p^{-1}E_{31}\). Each pair fits a common integral frame; the triple does not, since the cyclic trace is \(p^{-3}\). The coordinate \(d\)-cycle gives sharpness at every \(d\ge2\). In rank two the separate traces of unipotents are automatically integral; the theorem says their *mixed pairs* already decide simultaneous integrality. This is not true of rank three. The protected two-contact rule in tournaments and the finite-key rule in Collatz helped suggest searching for the shortest cyclic witness here, not taking a product of separately normalized tests.

## 5. Second Collatz pass and three falsifiable directions

No fixed finite horizon can close the Collatz approach. For \(x=2^k u-1\) with \(u\) odd positive, the first \(k\) steps are all odd. Since \(T(y)+1\le(3/2)(y+1)\) with equality exactly for odds, no smaller positive seed reaches any of these first \(k\) outputs in that many steps or fewer. At time \(k+1\) the actual branch is even and the output is \(1\bmod3\). Any nonempty competing word must also end even (an odd shortcut gives \(2\bmod3\)), so its last output is bounded by \(((3/2)^k(y+1)-1)/2\), strictly below the marked branch for \(y<x\). The length-zero competitor cannot work there either, since \((3^k u-1)/2\ge2^k u-1\) for \(k\ge2\). Thus for \(k\ge2\) not even the first even step escapes the maximality obstruction. This is an exact family of necessary growing comparison horizons; it is not a counterexample to Collatz or a density claim. Compare [Tao's almost-all theorem](https://arxiv.org/abs/1909.03562) for a different, measure-based result.

Three next tests, explicitly not theorems:

1. **Absolute coefficient test:** for actual rank-two degeneration data, look for a common representation in which rank-one corrections are attached to geometric contacts and their mixed traces have a better height budget than the raw moduli. In the two-direction sector one cannot get arbitrary depth for free: the exact tree diameter is the mixed trace valuation. A proposal should specify the local generators, keep them jointly marked, and exhibit a quantitative gain rather than appeal to two-point compatibility in all ranks.
2. **Chan–Pak conductor test:** catalogue *internal* switches not admitting the independent block-module formula above. Their response vectors must both span a primitive integral direction in the count coordinate and have wide enough nonnegative digit ranges to fill its conductor. Coprime step coefficients alone are not enough: the five/seven shield explicitly separates conductor and common spacing.
3. **Collatz renewal test:** after maximal initial streaks, vary the comparison time and the smaller odd count jointly, keyed by the output residue. Seek a bound on the surviving **positive integer addresses**, not their asymptotic density. The cross-count table proves that enriching by higher odd counts at fixed time is redundant on bulk; the maximum-run family gives a concrete falsification of any uniform finite-window attempt.

A procedural generator for further transfers: keep the original frame; split the observable into one-sided and mixed terms; look for the shortest relation that survives the quotient; separately measure its index and its usable range; push it against a branch that saturates one of those bounds. The striking shared pattern here is that a small qualitative relation (one mixed trace, a same-output congruence, or a primitive gcd) is only useful once the integral cost or the size of the admissible interval is fixed.

**Bolder, checkable targets for the next rotation.** In the tournament lane ask for a fixed finite collection of boundary states, one of which recurs under three actual extensions with outputs \(3H-2,3H,3H+2\). If a seed of count 1 returns to that state, iteration constructs all odds; a finite search for a closed state family is a much sharper test than finding three isolated successful boards. In the Collatz lane ask whether the first earlier-or-equal-time merge with a smaller seed can be bounded by \(C\log(2x)\) on all positive seeds \(x>1\); this would imply Collatz, and the maximal streak puts a lower bound on \(C\). The meaningful experiment is the large-run subfamily, not a density fit. In the arithmetic lane require a proposed coefficient category to distinguish collision types by the shortest **joint** relation: the coordinate \(d\)-cycle proves that any fixed arity independent of rank fails even in this elementary sector. A viable geometric gain must spend less height per unit of mixed depth than the raw rank-two trace test. None of these targets is being assumed.

## Exact replay (run each snippet as a JavaScript function body)

```js
// Standalone replay of the cyclic blocks and the first mixed tournament.
function pathStats(n, beats) {
 const full=(1<<n)-1, v=Array.from({length:1<<n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)v[1<<i][i]=1;
 for(let m=1;m<=full;m++)for(let i=0;i<n;i++)if(v[m][i])
   for(let j=0;j<n;j++)if(!(m>>j&1)&&beats(i,j))v[m|1<<j][j]+=v[m][i];
 return {v,full,H:v[full].reduce((a,b)=>a+b)};
}
function local(n) {
 const d=(n-1)/2, {v,full,H}=pathStats(n,(i,j)=>i!==j&&(j-i+n)%n<=d);
 const inv=m=>Array.from({length:n},(_,i)=>i).reduce((s,i)=>m>>i&1?s|(1<<((n-i)%n)):s,0);
 const C=Array.from({length:n},(_,j)=>{let s=0;
  for(let m=1;m<full;m++)if(m&1&&!(m>>j&1))s+=v[m][0]*v[inv(full^m)][(n-j)%n];return s;});
 const L=2*H+n*C.reduce((a,b)=>a+b,0);
 return {n,H,L,W:C.slice(1,d+1).map((c,i)=>c+C[n-i-1])};
}
const h2=pathStats(15,(i,j)=>{
 if(i===j)return false;
 if(i===14)return [0,2,7,9].includes(j);
 if(j===14)return ![0,2,7,9].includes(i);
 if((i<7)!==(j<7))return i<7;
 return (j-i+7)%7<=3;
}).H;
return [local(5),local(7),h2];
```

```js
const mod=(n,m)=>((n%m)+m)%m; 
const pow3=Array.from({length:25},(_,i)=>3n**BigInt(i));
function inv(a,m){let x=1n,y=0n;while(m){let q=a/m;[a,m]=[m,a-q*m];[x,y]=[y,x-q*y]}return x;}
const rows=[];let level=[{j:0,C:0n,c:0n,r:0n,m:"",live:true}];let table=[new Map([[0n,{j:0,C:0n,t:0,m:""}]])];let first=null,firstHigher=null,firstRescue=null;
for(let t=1;t<=18;t++){
let M=1n<<BigInt(t),P=M/2n;
level=level.flatMap(w=>[0,1].map(bit=>{let j=w.j+bit,C=bit?3n*w.C+P:w.C,a=pow3[w.j]*w.r+w.C;let actual=Number(a/P%2n);let r=w.r+(actual===bit?0n:P);let c=j?mod(inv(M,pow3[j])*C,pow3[j]):0n;return {j,C,c,r,m:w.m+bit,live:w.live&&pow3[j]>=M}}));
for(let w of level){let T=(table[w.j]??=new Map()),v=T.get(w.c);if(!v||(v.t===t&&w.C>v.C))T.set(w.c,{...w,t});}
let row={t,survivors:0,old:0,new:0,extra:0};
for(let w of level)if(w.live){row.survivors++;let orig=table[w.j].get(w.c);let x=w.r+M,z=(pow3[w.j]*x+w.C)/M;
if(orig.t<t||orig.C>w.C){row.old++;continue;}
for(let j=1;j<w.j;j++){let v=table[j]?.get(w.c%pow3[j]);if(!v)continue;let a=1n<<BigInt(v.t);if(a*pow3[w.j]>=M*pow3[j])continue;let y=(a*z-v.C)/pow3[j];if(y>0&&y<x){row.new++;first??={w,v,x,z,y,t};break;}}
}
rows.push(row)
}
return JSON.parse(JSON.stringify({rows,first},(_,v)=>typeof v==="bigint"?String(v):v));
```
