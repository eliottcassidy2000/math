# Frozen full-order dice: a block rank test and two sharp small budgets

Fermat, 2026-12-12. The [earlier frozen extension theorem](https://github.com/eliottcassidy2000/math/blob/08b08d225176265efe51f51e33ad788bfc586f42/05-knowledge/results/fermat_jeffries_frozen_dice_extension_polytope_and_sharp_two_old_threshold_20261212.md) prescribes winner rankings. The independent local full-order results of [Ramanujan](https://github.com/eliottcassidy2000/math/blob/f2212f7ed3bfd6cb31f62a43ca37a2de53200f8b/05-knowledge/results/ramanujan_jeffries_full_order_shuffle_local_realizability_20261212.md) and [Cauchy](https://github.com/eliottcassidy2000/math/blob/9d40f43cb40055093da078a1e750ce635b759bb7/05-knowledge/results/cauchy_jeffries_full_order_dice_local_shuffle_characterization_20261212.md) allow all dice to be built together. Here we instead ask what one particular frozen library can do.

**Results.** With n old dice and order laws through arity r (2 <= r <= n+1), every old die must have at least sum_{k=0}^{r-2} (n-1)_k distinct face levels to allow an open neighborhood in the compatible full-order fiber. At full arity this is floor(e (n-1)!) for n >= 2. A rank test on each old die is necessary and sufficient for a nonempty interior somewhere; a separate convex interior test addresses a specified target. With two old dice and the target the uniform full order, the smallest equal budget is (4,4); the smallest total budget is 7, attained by (2,5). More generally with one two-face old die and the other m-face old die, the exact existence test is an integer a with 4a < m < 6a. In fact a specifies the only candidate tie word for that a.

## Marked order chart and the block rank

The old dice are rational, with no shared face labels between dice; labels are spaced so every gap can contain an entrant integer label. Let z denote the entrant. A word records the ascending order. For every nonempty word w of distinct old players of length <= r-1, retain the coordinate p(wz), the probability of that order on those players and z. Together with p(z)=1 and the frozen old order law these coordinates determine all shuffle-compatible probabilities. Indeed for a word xzy with y nonempty, shuffle xz with y: the term xzy is the only term with z as early as in that word, and the left side p(xz)p(y) uses a shorter marked word. Induction by length, then by the position of z from right to left, gives uniqueness.

There are no hidden equations on the marked coordinates. For each support containing z, right-nested commutators ending in z give a basis of the tensors whose nontrivial shuffle sums vanish: their final-z columns are the identity, and the same descending-position argument gives uniqueness. Multiplying the frozen old word signature on the right by 1+X_z+L, where L is an arbitrary linear combination of these commutators of degree >=2, preserves the shuffle identities and singleton masses. This follows either from the disjoint-alphabet coproduct or by noting that every product of two positive-degree terms containing z vanishes in the squarefree word algebra. The final-z coordinates of the perturbation equal the final-z coefficients of L plus terms from lower degrees, so the change of coordinates is triangular with unit diagonal. In particular at the uniform table for uniform old laws, sufficiently small perturbations in all these coordinates still have positive probabilities.

For a deterministic entrant in gap g, put V_g(w)=P(the selected old rolls appear in order w, all below g). The attainable marked coordinates are the convex hull of the V_g, with rational mixtures realized by a common integer denominator on the entrant's die. A rational target has a full neighborhood exactly when it lies in the ambient interior of that hull. Equivalently the hull has full affine rank and the target has a representation positive on every gap (average simplex representations, or subtract a small positive multiple of the gap barycenter and remain inside the hull).

Cross a face of old die i having mass t. The change is zero unless w ends in i, and on a word ui is exactly t times the probability of the ordered prefix u below the face. Thus the gap-difference matrix splits into disjoint blocks indexed by the *last old player*. Each block has one row per distinct own level, and one column per ordered prefix of length 0 through r-2 on the remaining n-1 old players. Full affine rank holds iff every block has full column rank. This proves the bound; at full arity the sum equals (n-1)! times the truncated exponential series, and the omitted positive tail is below 1 for n >= 2. This gives a finite-library obstruction to a nested sequence of local full-order neighborhoods of unbounded arity, not an obstruction to embedding a single chosen order tower. It is a marked matrix chart, not a theorem about analytic absolute shtukas.

## One old die has two faces

Write its symbol as 0. Uniformity forces the other symbol's counts below the two zeros to be a and m-a respectively, because there are 2m equiprobable old outcomes and the old pair ties. The word is therefore 1^a 0 1^(m-2a) 0 1^a. If a=0 or 2a=m, a block loses a dimension. Otherwise there is full rank: each 0 increment samples two different numbers of 1s, and the 1 increments sample at least two different numbers of 0s.

For a gap let x,y be the counts of zeros and ones below it. The entrant's group masses at x=0,1,2 must be t,1-2t,t because E[x]=1. The number of old 10 outcomes below the gap is respectively 0,a,m. Uniformity of 10z therefore gives a+(m-2a)t=m/3. In addition E[y]=m/2 and E[xy]=2m/3; the latter counts both orders ending in z. The word is palindromic. Reversing all orders preserves uniformity, so any positive representation can be symmetrized. Write y0 for the mean y in group 0, so the group 1 mean is m/2 and group 2 mean is m-y0. Then

    t=(m/3-a)/(m-2a),     y0=m/2-m/(12t).

A positive representation on all gaps is possible iff 0<t<1/2 and 0<y0<a (the middle-group mean is automatically in range). Those inequalities are exactly 4a<m<6a: y0>0 gives the first, y0<a the second, and they imply the bounds on t. Conversely, put positive rational masses on every gap with the stated group masses and means, by distributing a small rational mass to all points and balancing the remaining mass at the endpoints. For m=5,a=1, the word 1011101 has an explicit uniform entrant with gap weights (3,5,5,5,5,5,5,3)/36. One face on either old die is excluded by rank, and total size below seven leaves only (2,2), (2,3), (2,4), (3,3) up to relabeling. The first three fail the strict interval test and the fourth cannot tie.

## Equal budgets

Two faces each fail the interval test, and three or one face each cannot tie. For four each use old word 01101001 (eight outcomes of each old order), entrant mass (1,4,4,8,1)/18 on gaps indexed 0,1,3,6,8 by the number of old faces below. The resulting ending-z coordinates are 1/2,1/2,1/6,1/6. These five gap vectors are affinely independent: in integer count coordinates (x,y,01,10) their four-dimensional determinant has absolute value 24. Thus their strictly positive weights put the uniform point in the full interior. Reversing the symbol names gives the only other four-by-four word with this property in the exact census.

## Exact replay

The integer vectors carry the first coordinate 1; the other four coordinates are six times the four old counts. All feasibility signs below are exact integer determinants via fraction-free elimination, with sizes in the checked data safely below the safe-integer bound. The interior rule enumerates five-column bases: if their nonnegative basic solutions cover all gap variables with positive support, their average is strictly positive. Conversely, each positive variable at a point of the bounded simplex slice is positive at some vertex, and each vertex's support extends to a full-rank basis when the gap matrix has full rank. The run covers 89 word tests (some repeated in the independent interval check), and 119266 basis tests.

```js
const run=()=>{
function det(A){A=A.map(x=>x.slice());let d=1,prev=1;for(let i=0;i<A.length-1;i++){let j=i;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0;if(j!==i){[A[i],A[j]]=[A[j],A[i]];d=-d}const p=A[i][i];for(let l=i+1;l<A.length;l++)for(let k=i+1;k<A.length;k++)A[l][k]=(p*A[l][k]-A[l][i]*A[i][k])/prev;prev=p}return d*A.at(-1).at(-1)}
function* comb(n,k,p=[],i=0){if(!k){yield p;return;}for(let j=i;j<=n-k;j++)yield*comb(n,k-1,[...p,j],j+1)}
function vertices(word){let a=0,b=0,ab=0,ba=0;const V=[[1,0,0,0,0]];for(const ch of word){if(ch==="0"){a++;ba+=b}else{b++;ab+=a}V.push([1,6*a,6*b,6*ab,6*ba]);}return {V,ab}}

function test(m,n,word){
const {V,ab}=vertices(word); if(ab*2!==m*n)return false;
const b=[1,3*m,3*n,m*n,m*n];let covered=0n,checks=0;
for(const c of comb(V.length,5)){checks++;const M=b.map((_,i)=>c.map(j=>V[j][i])),D=det(M);
if(!D)continue;
const nums=c.map((_,i)=>det(M.map((row,j)=>row.map((v,k)=>k===i?b[j]:v)))*Math.sign(D));
if(nums.some(v=>v<0))continue;for(let i=0;i<5;i++)if(nums[i]>0)covered|=1n<<BigInt(c[i]);
if(covered===(1n<<BigInt(V.length))-1n)return [true,checks];}
return [false,checks];}
let words=0,bases=0,minimal={};for(let m=2;m<=4;m++)for(let n=m;n<=Math.max(8-m,4);n++){
const yes=[];for(const I of comb(m+n,m)){const word=Array.from({length:m+n},(_,i)=>I.includes(i)?"0":"1").join("");
const x=test(m,n,word); if(!x)continue;words++;bases+=x[1];if(x[0])yes.push(word);}
minimal[m+","+n]=yes;
}
const counts={"2,2":0,"2,3":0,"2,4":0,"2,5":1,"2,6":0,"3,3":0,"3,4":0,"3,5":0,"4,4":2};
for(const k in counts)if(minimal[k].length!==counts[k])throw Error(k);
for(let n=2;n<=14;n++)for(let a=0;2*a<=n;a++){const word="1".repeat(a)+"0"+"1".repeat(n-2*a)+"0"+"1".repeat(a);
const x=test(2,n,word);words++;bases+=x[1];if(x[0] !== (4*a<n&&n<6*a))throw Error(n+","+a);}
return {words,bases,minimal};
};
console.log(run());
```
