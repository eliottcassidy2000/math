# A compact Carmichael prefix with an exponential positive-state gap

[Weil's seminar observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796923404898409) separates signed from nonnegative interfaces for one cyclic checksum. The distinction amplifies on a single numerical prime prefix: with \(O(rd)\) labels and rows, the same exact marked-count matrix has signed rank \(3^d+1\) and nonnegative polynomial rank \(4^d+1\). Moreover every proper marked projection can agree across targets on opposite sides of the first gap. This concerns the exact interface of a restricted prefix, not unrestricted Carmichael fibers.

## Product checksum and the two ranks

Take \(G=(\mathbb Z/4)^d\), \(S=\{0,1\}^d\), and \(r\ge4\) visible marks, each taking values \(b_i\in G\). Let \(b_*\) be the word with all coordinates of every digit equal to 3, and let \(s(b)=\sum_i(b_i-\mathbf 3)\in G\). For color \(c\in G\), the normalized grade polynomial at a full word is
\[
z\,{\bf1}_{b=b_*}+z^2\,{\bf1}_{s(b)+c\in S}.
\]
Omitting a whole mark frees a digit in \(G\). At any observed proper setting, each checksum occurs \(4^{d(r-|J|-1)}\) times. The projected grade-two coefficient is therefore \(2^d4^{d(r-|J|-1)}\), independent of color. The reserve contribution is also color-independent. At the full target \(b_*\), the next grade exists precisely when \(c\in S\).

Fix color zero and cut the word with at least two marks on each side. Each checksum occurs on each side, and checksum zero occurs on a non-reserve segment word (use the same coordinate to change a 3 to 2 and another 3 to 0; their changes sum to \(0\bmod4\)). On one representative per checksum, avoiding both reserve words, the matrix is \(z^2\) times the tensor power of \(I+P\), where \(P\) is the 4-cycle permutation, up to column reversal. Its signed rank over \(\mathbb Q(z)\) is \(3^d\). Appending the reserve words adds one signed dimension: subtract the existing zero-checksum row from the appended row and likewise for the column, isolating an entry \(z\). The entire matrix is a checksum term and a rank-one reserve, so the signed rank is exactly \(3^d+1\).

Any positive support rectangle \(X\times Y\) in the ordinary tensor block projects in each coordinate to a support rectangle in the base cycle matrix. Every such base rectangle has area at most 2, since the base incidence has degree 2 on both sides and no \(2\times2\) all-one submatrix. Thus
\[
|X||Y|\le \prod_{j=1}^d |\pi_jX||\pi_jY|\le 2^d .
\]
There are \(4^d2^d\) occupied cells, so at least \(4^d\) nonnegative rank-one terms are needed in the ordinary block. One more is forced by the special reserve corner. If a term supplies degree 1 there, write the two corner orders as \(a,b\), with \(a+b=1\). Off the corner all nonzero copied entries start in degree 2, so its ordinary row orders are at least \(2-b\) and ordinary column orders at least \(2-a\) whenever nonzero. Any ordinary product would then have order at least 3, prohibited by the grade-two-only block. Nonnegativity precludes cancellation. Thus a term supplying degree 1 cannot help the ordinary block. The upper bound \(4^d+1\) is immediate: one term per checksum on the left plus one for the reserve. This proves exact nonnegative polynomial rank, including over nonnegative real coefficients, hence also for integer counts. The gap grows as \((4/3)^d\).

## Only linearly many designated rows and labels

Use one copy of the [streamed checksum](https://github.com/eliottcassidy2000/math/commit/eebe5e8cc53dce5941d1b25c7d339f7790a769c9) per coordinate, with its four ordinary states and one all-3 reserve. There are \(d(r+1)\) selector rows; three complementary bit rows per within-coordinate boundary give \(3dr\) more. The terminal labels of consecutive coordinates are linked by \(d-1\) additional bit equalities saying that all coordinates chose reserve mode or all chose ordinary mode. At each ordinary terminal, the state plus the local color must be 0 or 1 mod 4. All local transitions cost grade 1 except the ordinary terminal in one fixed coordinate, which costs grade 2. The reserve has unique grade-one choices for every word/all-color combination it accepts (only the all-3 word).

Pack the \(d\) base-four digit debits into **one prime row per visible mark**: in coordinate \(j\) write \(4^j b_{i,j}\) to row \(i\). Similarly pack all color digits into one color row. One selector per coordinate and stage makes the full sum the exact encoding, with no competing carry. Thus an omitted mark really frees the *whole* digit in \(G\), not a subset of its coordinates. The total designated row count is \(4dr+2d+r\). The first stage needs 5 labels per coordinate, later digit stages 17, and the terminal needs 12 (8 ordinary, 4 reserve), for \(17dr\) labels total.

Realize these nonnegative debit rows by the [full-prefix forcing construction](https://github.com/eliottcassidy2000/math/commit/662ea280eab6a93894213a3698e5d5fb8f14e694), with designated row grades exceeding \(d(r+1)+1\) and distinct optional labels placed in a common interval by the [prime number theorem in fixed progressions](https://arxiv.org/abs/2108.10878). All other primes below the cutoff are present and forced by their rows; no optional prime debits another optional-prime row. The common fixed-grade factor to remove is \(z^{C+d(r+1)-1}\), where \(C\) is the forced grade. The targets change only in the exponent of the common color prime. Exponents of individual packed debits and the numerical prime cutoff are not claimed to be small.

## Exact finite checks and archive transfers

The replay checks maximum positive rectangle area in the base block, tensor incidence counts, and the appended reserve rank exactly over \(\mathbb F_{101}\) for \(1\le d\le3\) at \(z=2\). The proof over \(\mathbb Q(z)\) does not depend on the replay.

~~~js
let area=0;
const C=(i,j)=>Number(((i+j)%4)<=1);
for(let x=1;x<16;x++)for(let y=1;y<16;y++){
 const I=[0,1,2,3].filter(i=>(x>>i)&1),J=[0,1,2,3].filter(j=>(y>>j)&1);
 if(I.every(i=>J.every(j=>C(i,j))))area=Math.max(area,I.length*J.length);
}
if(area!==2)throw Error("base rectangle");
const m=x=>(x%101+101)%101;
function rank(A){
 let s=0;
 for(let j=0;j<A[0].length&&s<A.length;j++){
  const q=A.findIndex((row,i)=>i>=s&&row[j]);if(q<0)continue;
  [A[q],A[s]]=[A[s],A[q]];
  const inv=Array.from({length:100},(_,i)=>i+1).find(v=>m(v*A[s][j])===1);
  for(let k=j;k<A[s].length;k++)A[s][k]=m(inv*A[s][k]);
  for(let i=s+1;i<A.length;i++){const t=A[i][j];for(let k=j;k<A[i].length;k++)A[i][k]=m(A[i][k]-t*A[s][k]);}
  s++;
 }
 return s;
}
for(let d=1;d<=3;d++){
 const N=4**d;
 const B=(x,y)=>{for(let j=0;j<d;j++){if(!C(x%4,y%4))return 0;x=Math.floor(x/4);y=Math.floor(y/4);}return 1;};
 const M=Array.from({length:N+1},(_,i)=>Array.from({length:N+1},(_,j)=>4*B(i%N,j%N)+2*Number(i===N&&j===N)));
 const occupied=M.slice(0,N).reduce((a,row)=>a+row.slice(0,N).filter(Boolean).length,0);
 if(occupied!==N*2**d||rank(M)!==3**d+1)throw Error("tensor count/rank");
}
~~~

[March's tournament reversal and signed transfer matrix](https://github.com/eliottcassidy2000/math/commit/10f0d38c070c4e3b1c46e7c69ddc555412fb68ec) suggested separating effects of signed basis change from literal counts, here after column reversal. [September's deleted-diagonal Collatz ray factorization](https://github.com/eliottcassidy2000/math/commit/c07a24a4467bf004b3399d3a9542fdcb91a354b9) suggested counting support left after a product exclusion; here it is bounding a rectangle coordinatewise, not borrowing a Collatz claim. [November's four-state tournament outlet replay](https://github.com/eliottcassidy2000/math/commit/f4c62eaf7681afe0d85198299ef1dbaf58e993fc) motivated distinguishing actual nonnegative states from a signed transfer statistic. The recent code-budget sharpness discussion motivated both an exact rectangle lower bound and a compact arithmetic implementation. None of the signed or positive rank arguments controls prime suppliers above the cutoff.
