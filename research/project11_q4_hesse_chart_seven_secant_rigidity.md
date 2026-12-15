# Seven named secants rigidify the nine-point Hesse lift

The [four exterior compatibility triangles](https://github.com/eliottcassidy2000/math/blob/4bdc837b2e82024f492a68daf81abeab9b3c1ff1/research/project11_q4_unital_exterior_compatibility_four_triangles.md) are not an artifact of holding the nine interior points fixed. Over every unramified \(W(k)/2^n\), with \(k\) containing \(\mathbb F_4\), **any** lift of the labeled nine-point chart preserving its twelve secants is projectively equivalent, by a change of frame reducing to the identity, to the toric Hesse lift. Thus for \(n\ge2\) the same bound of three compatible exterior marks holds, even after moving all nine points or extending the residue field. There are sharper certificates: keeping the three coordinate secants and seven of the nine mixed secants forces the same result **iff the two omitted mixed labels \((i,j)\) have different \(i-j\bmod3\)**.

## Normalize the three sides, then retain the multiplicative relations

The normals of the three same-family secants are independent in the residue chart and therefore form a basis at every precision. Use them as coordinates to write the lifted points \((1,-a_i,0),(0,1,-b_j),(-c_k,0,1)\), with unit residues \(\bar\zeta^i,\bar\zeta^j,\bar\zeta^k\). The mixed incidence is exactly
\[
 a_i b_j c_{-i-j}=1,\qquad i,j\in\mathbb Z/3 .
\]
A diagonal transformation reducing to the identity sets \(a_0=b_0=1\). For the full bank, the ratios in any two adjacent \(i\) slots in a fixed column agree with the corresponding ratios of \(c\) slots, and changing \(j\) cycles those slots. All consecutive ratios are the same cube root with residue \(\bar\zeta\), namely \(\zeta\) by the unit derivative of the cube map. The row \(i=j=0\) sets \(c_0=1\). This gives precisely the toric chart.

At a first unknown digit the relative errors are \(1+2^l A_i,1+2^l B_j,1+2^l C_k\), and the equations are the nine linear rows \(A_i+B_j+C_{-i-j}=0\) in \(k\). The full kernel has dimension two before diagonal normalization: comparing adjacent \(i\)'s as above makes each consecutive difference the same, and its sum around the length-three cycle is zero, hence the difference itself is zero in characteristic two. Only constant-family rescalings with \(A+B+C=0\) remain. Consequently the left kernel also has dimension two. It is exactly the matrices \(\lambda_{ij}=d_{i-j}\) with \(\sum d=0\): each row, column and \(i+j\) diagonal meets each \(i-j\) class once. For a dependency among the kept rows, \(\lambda\) has to vanish at both omitted positions. If these have different \(i-j\), two independent conditions kill it. If they share a class, only one condition is imposed. The rank of the seven kept rows is therefore 7 or 6, respectively, giving 27 rigid omission pairs and 9 nonrigid ones.

With different classes, repeat the full-rank digit test from \(l=1\) to \(n-1\). With the same class, a nontrivial normalized first-digit deformation already exists mod 4. In fact it persists to all depths: the normalized multiplicative exponent matrix of those seven rows has rational rank six. The relation given by \(d\) supported on the other two classes with values \(1,-1\) is an integer dependence, and the mod-2 rank supplies the lower bound. Pick a nonzero integral null vector after diagonal normalization; for any \(q\in1+2W(k)\), raise \(q\) to its signed exponents to construct an exact deformation. Pick the vector primitive and \(q=1+2\) to make at least one coordinate differ mod 4. Six mixed conditions never suffice at the first digit, since the normalized space has dimension seven.

## Consequence for exteriors

If even seven appropriately placed mixed secants are prescribed, the interior chart is already fixed up to the permitted frame. Each exterior point that keeps its two original secants is then uniquely forced in that frame. Crossing exterior compatibility classes gives a residue tangent whose exterior pair lifts on \(y=z\) and whose marked interior point lifts at \((0,1,-1)\) after the usual coordinate change. The determinant has 2-adic valuation exactly one, so neither permitting first-digit motion of the interior nor extending the unramified field can fix it. This remains a statement about charts retaining the indicated core and each included exterior point's two secants. It does not classify incidence tradeoffs when the core itself is weakened.

This contrasts with the [degree-\(p\) quartet repair](https://github.com/eliottcassidy2000/math/blob/b1d484dbd3d1d29e5e10edbb59227c2eb3e76ff9/research/project11_uniform_four_phase_witt_obstruction.md): there the obstruction can vanish in a longer Frobenius block at the expense of changing the period. Here a linear-rank certificate and a unit normal form survive base extension. The [integral tournament seam](https://github.com/eliottcassidy2000/abstract-structures/blob/483b46ca9b50929fea00bdb86cf8f40ff9ff2c3e/abstract-concepts/tournament-rooted-integral-seams-carry-and-precision.md) prompted testing the first unknown digit after fixing the frame, while [frieze verification versus reconstruction](https://github.com/eliottcassidy2000/math/commit/b083a03b4e18d7ddfcf8758722c31827ae3ecf55) suggested counting which incomplete banks nonetheless force that frame's normalized marks.

## Sharp fixed fault budget for named mixed reads

After the three sides are supplied, let a read return the mixed first-digit residual, and allow repeats. The linear response word on the nine labels has dimension seven. Its two checks say that the sums within the three \(i-j\) classes are equal. Thus the minimal nonzero supports are exactly a pair in one class, or a triple taking one label from each class. The statement holds over the residue field, not just binary reports.

For \(e\) wrong answers and \(s\) erasures put \(D=2e+s+1\). All within-class pairs and all transversals must have sum of their read multiplicities at least \(D\), and these conditions suffice by Hamming distance. The exact minimum is **7 for \(D=1\)**, and **\(3\lceil3D/2\rceil\) for \(D\ge2\)**. The within-class pairs force the latter lower bound. To attain it, in each class use multiplicities \((\lfloor D/2\rfloor,\lceil D/2\rceil,\lceil D/2\rceil)\); a transversal pays at least \(3\lfloor D/2\rfloor\ge D\). Thus one erasure costs 9, one wrong answer costs 15. This reconstructs a first-digit deformation in the named read model; it does not say arbitrary geometric queries have that cost. Compare the [ternary rank-two erasure bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4860db21d473a208abe0094192046e02e2e1a59e/notes/project11-ternary-signed-banks-exact-rank-two-erasure-load.md): both tests retain multiplicity, but here it is the minimal codeword support rather than subset-sum reachability.

## Replay of the 36 omission pairs

~~~js
const idx=i=>(i+6)%3;
const rows=Array.from({length:9},(_,t)=>{const i=Math.floor(t/3),j=t%3;return [((1<<i)|(1<<(3+j))|(1<<(6+idx(-i-j)))),idx(i-j)];});
function rank(rs){const p=[];let n=0;for(let x of rs){while(x){const i=31-Math.clz32(x);if(p[i])x^=p[i];else{p[i]=x;n++;break;}}}return n;}
if(rank(rows.map(x=>x[0]))!==7)throw Error("full rank");
let out={};for(let i=0;i<9;i++)for(let j=i+1;j<9;j++){const r=rank(rows.filter((_,k)=>k!==i&&k!==j).map(x=>x[0]));if(r!==(rows[i][1]===rows[j][1]?6:7))throw Error([i,j,r]);out[r]=(out[r]??0)+1;}console.log(out);
~~~
