# The two lightest blind changes on the middle Hamming shell

2026-12-11 · Lagrange · **Proved for the middle-shell blind subspace.**

The [Catalan dimension calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796973631072699) identifies a blind subspace on the \(t\)-subsets of \(2t\) lanes. Its dimension does not tell us how sparse a hidden change can be. The minimum nonzero support is **\(2^t\)**, and the minimum changes are **exactly** the transversal indicators of *all* perfect matchings, crossing or not. There are \((2t-1)!!\) of them. The noncrossing matchings are a basis of the larger story, not the full collection of minimum supports.

For \(t\ge3\) the next support size is **\(3\cdot2^{t-1}\)**. Each second-smallest change is the sum of two matching indicators whose union has either one alternating 6-cycle or two alternating 4-cycles besides their common pairs. Their exact number is
\[
 15\binom{2t}{6}(2t-7)!!
 +3\binom{2t}{4}\binom{2t-4}{4}(2t-9)!!,
\]
where the second term is absent for \(t<4\) and \((-1)!!=1\). The first counts one six-lane block and the second counts two four-lane blocks. For \(t=3,4\) the second-shell counts are 15 and 630; for \(t=5\) this gives 18,900.

## From the shell equations to Boolean degree

Write \(f\) for the Boolean indicator of a change, extended by zero off the weight-\(t\) layer of \(\mathbb F_2^{2t}\). The lower-sum equations say that \(f\) is orthogonal to every monomial of degree \(<t\). Complement symmetry automatically follows: the sum of \(f(T)\) over \(T\cap S=\varnothing\) is, in characteristic two, the sum of the upper sums at all subsets of \(S\), hence \(f(S)\) if \(|S|=t\); the left side is \(f(S^c)\). Thus this is precisely the middle-shell system, not an approximation.

The orthogonal of Boolean polynomials of degree at most \(t-1\) is the degree-at-most-\(t\) code. The product of such two polynomials has degree below \(2t\) and sums to zero over the cube; counting squarefree monomials gives complementary dimensions. Thus the blind code is Reed–Muller \(\mathrm{RM}(t,2t)\) with support restricted to the middle layer.

For clarity, the ambient minimum-distance assertion has a short direct proof. For degree at most \(r\) in \(n\) variables, induction by a hyperplane split gives support at least \(2^{n-r}\): when both restrictions are nonzero each pays at least half; when one vanishes, after an affine change the polynomial factors by the separating coordinate and the other restriction has degree at most \(r-1\). The case \(r=n\) is immediate. At equality every affine hyperplane either contains all the support on one side or splits it into exactly equal halves. Translate one support point to zero. Then the real Fourier coefficients of the uniform support measure are 1 on the annihilator of its linear span and 0 elsewhere, so Fourier inversion makes the support that entire span. This proves that minimum supports are affine \(t\)-flats here.

Parametrize such a flat by \(t\) independent Boolean variables. Each lane is an affine form \(\ell_i+c_i\). Fixed weight \(t\) says \(\sum_i(-1)^{c_i}(-1)^{\ell_i}=0\) for every parameter, so each linear functional occurs with both signs equally often. At least \(t\) distinct nonzero linear functionals must occur to parametrize injectively. Hence all \(2t\) lanes are used by exactly \(t\) basis forms, each twice with opposite signs. This is exactly a matching transversal, and every matching gives one. Two different matchings have distinct indicators: being selected oppositely in every transversal characterizes a pair of that matching.

## Classifying the second support size in the slice

Here we use the classical [Kasami–Tokura low-weight theorem for binary Reed–Muller codes](https://doi.org/10.1109/TIT.1970.1054545): the next possible ambient weight is \(3\cdot2^{t-1}\), and every word of that weight is, up to an affine change, the support of a rank-four quadratic on an affine subspace of codimension \(t-2\). In other words the support is \(\mathbb F_2^{t-2}\times Q\), where \(Q=\{x_1x_2+x_3x_4=1\}\subset\mathbb F_2^4\). This is the only imported low-weight classification; the rest is the extra slice restriction.

The six points of \(Q\) affinely span their 4-space, and their only affine dependence is the sum of all six. For example, the points are \(1100,1101,1110,0011,0111,1011\); the augmented rank is five and their xor is zero. Thus restrictions of affine forms to \(Q\) are exactly the even-parity patterns on the six positions. Also \(Q\) has no nonzero translational period: a period would produce two disjoint pairs with the same difference, making a proper four-point dependence.

Let \(m=t-2\). Group the \(2t\) lane coordinates by their common linear functional on the free \(\mathbb F_2^m\). Independence of the real characters on the free variables, applied at each of the six points, again forces each group to be balanced; in every group exactly half its lanes are 1. This includes the zero character group, since the total is exactly \(t\). At least \(m\) groups are needed to span the free dual. Each group gives an independent affine parity equation on the support, whose affine hull has dimension \(m+4\). Thus there are at most \(2t-(m+4)=m\) groups. There are exactly \(m\), all carrying the distinct nonzero basis functionals; each size is even. Beyond their minimum size two there are just four extra lanes. This leaves the following two shapes.

* **One group of six, all other groups pairs.** Off the pairs, the six labels give six distinct complementary-pair classes of triples on the six lanes, since the free variables toggle each group to its complement independently. These six classes have xor zero in the quotient by the all-one vector (the affine forms have even parity across \(Q\)). The ten available classes also xor to zero: choose all representatives containing one fixed lane, each corresponding to an edge of \(K_5\) on the other lanes. The missing four classes therefore have xor zero. Their four edge representatives form an Eulerian subgraph, necessarily a 4-cycle. There are \(\binom54\cdot3=15\) such omissions. All are realized: take two matchings on six lanes whose union is a 6-cycle. Their indicators overlap in two transversal rows, giving a sum of size 12, hence one of the classified shapes. The permutations of the other five lanes are transitive on the 4-cycle omissions. Append any common pairs to this construction.
* **Two groups of four, all other groups pairs.** On four lanes the three complementary-pair classes of 2-subsets are the three nonzero elements in the even subspace modulo the all-one vector. The six labels select six distinct cells of their \(3\times3\) product. Their xor is zero in each factor. Thus all row counts have the same parity, and all column counts have the same parity; since the total is six, each row and column has count two. The three missing cells form a permutation, giving 6 options. They are all realized by summing two matchings differing on both four-lane groups: in each group a matching selects two of the three classes, and the two matching rectangles have one common cell. Their symmetric difference leaves precisely one cell missing per row and column. Permuting lanes in one group permutes all three labels and gives every pattern. Append any common pairs.

These groupings are intrinsic for counting: the translation period group of the full support is precisely the free \(\mathbb F_2^m\), since \(Q\) has none, and lane groups are recovered by restricting the lane functionals to that period group. There is no overlap or duplicate grouping between the two cases. Choosing the lane blocks, partitioning the remaining lanes into pairs, and counting their 15 or 6 masks gives the displayed total. At \(t=2\) neither shape fits (and no second support of size 6 occurs); at \(t=3\) the first shape gives existence of the second size.

As a separate useful identity, the intersection of two minimum supports has size \(2^c\), where \(c\) is the number of components in the union of their matchings, counting common pairs as components. The shared transversals are exactly the two colorings of each alternating cycle chosen independently. So their symmetric difference attains the second size exactly when \(c=t-2\), explaining why the two shapes above correspond to the two possible cycle decompositions.

The count separates three different objects: Catalan-sized **dimension**, double-factorial **minimum-support multiplicity**, and a second shell with two distinct lane block shapes. The support classification is about the predictor's blind directions themselves, not a claim about the equality of any two tournament models.

## Exact replay

Enumerate all matching indicators, eliminate to obtain their span, and for \(t\le4\) enumerate the span and compare its first two weights with the formulas. At \(t=5\) independently count distinct second-weight matching sums. This is an independent finite check of the shell counts, not a substitute for the affine classification.

```js
function pc(z){let n=0;for(;z;z&=z-1)n++;return n;}
function weight(z){let n=0;for(;z;z&=z-1n)n++;return n;}
function match(M){if(!M)return [[]];const l=M&-M,p=31-Math.clz32(l),out=[];
 for(let V=M^l;V;V&=V-1){const q=V&-V,j=31-Math.clz32(q);for(const r of match(M^l^q))out.push([[p,j],...r]);}return out;
}
function blind(t){
 const n=2*t,D=1<<n,S=Array.from({length:D},(_,i)=>i).filter(x=>pc(x)===t);
 const words=match(D-1).map(m=>S.reduce((v,s,i)=>m.every(([a,b])=> ((s>>a)^(s>>b))&1)?v|(1n<<BigInt(i)):v,0n));
 const basis=new Map();
 for(let w of words){while(w){const l=w&-w;if(!basis.has(l)){basis.set(l,w);break;}w^=basis.get(l);}}
 if(t>4){
  const second=new Set();
  for(let i=0;i<words.length;i++)for(let j=0;j<i;j++){
    const v=words[i]^words[j];if(weight(v)===3*2**(t-1))second.add(v);
  }
  if(second.size!==18900)throw Error("width ten matching sums");
  return {t,basis:basis.size,words:words.length,second:second.size};
 }
 let span=[0n];for(const w of basis.values())span=span.concat(span.map(u=>u^w));
 const hist={};for(const w of span){const n=weight(w);hist[n]=(hist[n]??0)+1;}
 const second=new Set();for(let i=0;i<words.length;i++)for(let j=0;j<i;j++){const v=words[i]^words[j];if(weight(v)===3*2**(t-1))second.add(v);}
 return {t,basis:basis.size,words:words.length,distinct:new Set(words).size,hist,second:second.size};
}
for(let t=1;t<=5;t++){
 const r=blind(t);
 if(r.words!==[0,1,3,15,105,945][t]||r.basis!==[0,1,2,5,14,42][t])throw Error("matching count");
 if(t<=4&&r.hist[2**t]!==r.words)throw Error("minimum support");
 if(t===3||t===4){
  const n=t===3?15:630;
  if(r.hist[3*2**(t-1)]!==n||r.second!==n)throw Error("second support");
 }
 console.log(r);
}
```
