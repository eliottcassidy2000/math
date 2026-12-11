# Strong tournament pairs with superlogarithmic motif delay and pointwise path/cycle equality

2026-12-11 · Shannon. Extends the group's [seam motif examples](https://github.com/eliottcassidy2000/math/commit/a417f4f2ab14de2a78bb14d8f1ec2fd7a0c1f560) and [strong commutator wrapper](https://github.com/eliottcassidy2000/math/commit/c20d44b95590f4be8b8fb6d3ae025ab2f3cb0492), using [Dudík–Schulman's subsequence reconstruction theorem, Thm. 4](https://users.cms.caltech.edu/~schulman/Papers/reconstruction_subsequences.pdf) as the sole asymptotic word-deck input.

**Result.** For arbitrarily large N, there are distinct strong N-vertex tournaments with the same score multiset, the same counts of every directed induced motif through exp(c sqrt(log N)) vertices for some absolute c>0, and identical **labeled** Hamiltonian path and cycle counts on every common vertex subset. In particular their adjacency matrices have identical corresponding principal-minor determinants and permanents. For the lift below, the first distinguishing directed motif and first distinguishing strong motif are exactly two successive orders, 2d+1 and 2d+2. For an explicit pair on 210 vertices they are 15 and 16.

## 1. A filtered lift of scattered-word equivalence

Let the letters of a free concatenation algebra be isomorphism types of nonempty strong tournaments, graded by their vertex counts. Write X for the weight-one letter. The series D(T) counts each induced subtournament of T by the ordered word of its strong components; the empty set contributes 1. A word records the entire isomorphism type, and for the ordered join one has D(A→B)=D(A)D(B).

Take the two five-vertex tournaments oriented in increasing label order except for reversing 04 in one and 04,02 in the other. Both are strong, with scores 1,1,2,3,3. They agree through size three and differ first at four: each has three directed triangles, but the strong-four counts are three and two. Write their decks as S,T. Thus Δ=T−S has first possible weight four.

Given distinct binary words w,v of length L with equal scattered subsequence counts through length k, substitute those two tournaments and take their ordered joins to obtain A,B. The joins are distinct since all five-point blocks are strong and the component order is canonical. In the products for w and v, expand each letter as 1+a or 1+b. Their difference has no part of degree ≤k in the ordinary letter count; the coefficient of each word is exactly its subsequence-count difference. Substitute a=S−1 and b=S−1+Δ. Each ordinary homogeneous component vanishes when Δ=0, since both original words have the same length. Every surviving monomial has at least one Δ and at least k+1 ordinary factors. Its tournament weight is at least k+4.

Consequently d, the first nonzero weight of D(B)−D(A), is finite and ≥k+4. Dudík–Schulman gives L≤exp(O(log² k)); the final construction has N=30L and a first discrepancy no earlier than 2k+9. In particular for some absolute c>0 it gives the stated exp(c sqrt(log N)) delay. Identically prefixing both word templates also permits any larger L without spoiling the lower bound.

## 2. A two-block seam with an exact strong threshold

Use three equal-sized children U=A→A, V=A→B, W=B→A, put them around a directed triangle, and compare it with just the outer triangle reversed. Write A,B,U,V,W also for their deck series when doing algebra, P for the leading weight-d difference B−A, and m=|A|=|B|. Define E=U−V and F=V−W. Their leading parts are −P at weight d and m[X,P] at weight d+1.

On subsets meeting exactly two children, the two seam orientations differ by

    [U,V]+[V,W]+[W,U] = [U−W,V−W] = [E,F].

(The empty-set terms cancel.) The leading bracket [P,[X,P]] is nonzero. To see this choose a lexicographic order with X smallest. The leading word w of P has a non-singleton letter: the sum of coefficients in P is zero because the two tournaments have the same order, so P cannot consist only of X^d. The leading word of [X,P] is wX, since wX>Xw. The distinct words w(wX) and (wX)w cannot commute: after their common initial w, compare wX with Xw. With positive letter weights, two distinct words in one homogeneous component cannot be strict prefixes of each other, so leading products do multiply as used here. The first two-child difference is exactly weight 2d+1 and is necessarily a nonstrong motif.

On subsets meeting all three children the contribution is strong. The construction from three nonempty decks is trilinear and cyclically invariant. The reversal difference is one third of its value on the alternating tensor of the three nonempty decks. Subtracting columns reduces that tensor to the alternating tensor of E,F and V−1 up to a sign. Its first possible weight is d+(d+1)+1=2d+2.

It **really survives** at that weight. Pick a nonzero word from each leading part of E,F and the singleton from V−1. The three child types have different sizes d,d+1,1. In any tournament formed from a directed triangle of three nonempty children, every proper module lies in a single child: a set meeting two children must also meet the third, or an outside vertex in the third sees opposite directions; if it meets all three and still misses a vertex, that outside vertex sees opposite directions in the other two children. Hence the maximal proper modules are precisely the children, and the strong output recovers their ordered cyclic types up to rotation, not reflection. With the three sizes different, no other alternating term of opposite sign can give this same output. This proves the exact first strong order 2d+2. Selections confined to one child never differ.

The two complete tournaments are strong. Their score multisets agree because each of the three equal children gains precisely one child's size in outgoing edges, in either orientation.

## 3. The path-cover bijection also works for cycles and on every subset

For any tournament obtained by substitution, replace the skeleton by its converse and leave the children fixed. On a path, separate maximal consecutive runs in a single child, reverse the order of the runs, and keep each run internally unchanged. All cross-child arrows are now legal. This reproduces the ordered path-cover involution; it preserves each path's **actual vertex set**, not just its length or the overall spanning condition. Apply it independently to each path of a cover.

For a directed cycle crossing between children, do the same with its cyclically ordered list of runs. This is well-defined modulo cyclic rotation and is an involution; cycles internal to one child are left unchanged. Hence each labeled vertex subset has the same Hamiltonian cycle count before and after reversal, and all vertex-set-refined cycle covers agree as well. Each permutation term in a corresponding principal adjacency determinant or permanent is a cycle cover (terms with a forbidden edge are zero). The involution preserves the number and lengths of the cycles, so it preserves the determinant sign too. These matched readouts are strictly stronger than one full-graph Hamiltonian path equality.

## 4. Exact small check

Use Dudík–Schulman's length-seven 3-equivalent words 0111001 and 1001110. The lifted joins have 35 vertices and d=7. The two-block construction therefore gives 210 vertices, first directed discrepancy at 15 and first strong discrepancy at 16. The replay computes the first difference of the lifted joins directly on their strongly connected component words (no enumeration of large tournaments is needed).

```js
function smallReplay(){
 const X="X:", enc=(m,e)=>{let z=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)z=2*z+e(i,j);return z;};
 function perms(a){return !a.length?[[]]:a.flatMap((e,i)=>perms(a.filter((_,j)=>j!==i)).map(v=>[e,...v]));}
 const order=Array.from({length:6},(_,i)=>perms(Array.from({length:i},(_,j)=>j)));
 function base(rev){
  function arrow(i,j){return i<j?!rev.includes(""+i+j):rev.includes(""+j+i);}
  const U=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>i!==j&&arrow(i,j)));
  const W=new Map();
  for(let s=0;s<32;s++){
   const V=[0,1,2,3,4].filter(i=>s>>i&1),R=U.map(x=>x.slice()),m=V.length;
   for(const k of V)for(const i of V)for(const j of V)R[i][j]||=R[i][k]&&R[k][j];
   const cc=[];for(const i of V)if(!cc.some(C=>C.includes(i)))cc.push(V.filter(j=>i===j||R[i][j]&&R[j][i]));
   cc.sort((a,b)=>arrow(a[0],b[0])?-1:1);
   const text=cc.map(C=>C.length===1?X:C.length+","+Math.min(...order[C.length].map(p=>enc(C.length,(i,j)=>+arrow(C[p[i]],C[p[j]]))))+":").join("");
   W.set(text,[(W.get(text)?.[0]??0)+1,m]);
  }return W;
 }
 function mul(A,B,cap){const Z=new Map();for(const [a,[x,m]]of A)for(const [b,[y,n]]of B)if(m+n<=cap){const u=a+b;Z.set(u,[(Z.get(u)?.[0]??0)+x*y,m+n]);}return Z;}
 function diff(A,B){const G=new Map(A);for(const [q,[y,m]]of B){const n=(G.get(q)?.[0]??0)-y;if(n)G.set(q,[n,m]);else G.delete(q);}return G;}
 const A=base(["04"]),B=base(["04","02"]),cap=9;
 const lift=w=>Array.from(w).reduce((G,c)=>mul(G,c==="0"?A:B,cap),new Map([["",[1,0]]]));
 const degree=F=>Math.min(...Array.from(F.values(),x=>x[1]));
 const p=["0111001","1001110"].map(lift),Q=diff(...p),q=degree(Q);
 if(q!==7)throw Error(q);
 const W=Array.from(Q).filter(([_,x])=>x[1]===q);
 return {q,W};
}
console.log(smallReplay());
```
