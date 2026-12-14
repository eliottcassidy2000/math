# Exact fixed probe budget for one error and one erasure in the quadratic apex read

Use [Shannon's reduction](https://github.com/eliottcassidy2000/math/blob/b53d0d9ac0f92432d62b53110448ed0a49ead843/research/gilbreath_quadratic_apex_one_error_exact_probe_budget_20261214.md) for the physical apex-only integer family at odd depth \(d\ge3\). Correcting one adversarial error and one marked erasure needs pair distance at least four: an erased coordinate can remove one disagreement and a wrong bit on either side can hide two more. The complement pair in the quadratic model makes this equivalent to a binary linear \([n,d,\ge4]\) code containing the all-ones word. Masks remain physical by the same compiler. This also solves the budget for three marked erasures.

Put \(r=\min\{j:d+j\le2^{j-1}\}\) and \(n=d+r\). The exact minimum is:

- If \(n\) is even, use \(n\) except at \(n=2^{r-1}-2\), where use \(n+1\).
- If \(n\) is odd, use \(n\) exactly when \(r\ge8\) and \(n\le5\cdot2^{r-4}-5\); otherwise use \(n+1\).

For instance depths \(3,5,7,9,11\) need \(8,10,12,15,16\) reads. Depth 67 needs 75; depth 69 needs 78. This solves the stated noisy symbolic experiment, not a prime-wall estimation problem.

## Parity-check columns and puncturing

Distance four says the check columns are distinct nonzero vectors with no triangle \(a+b=c\). Containing the all-ones word says their sum is zero. Full check rank is required. Puncturing one coordinate must leave a distance-three code of the same dimension and containing ones, giving \(n\le2^{r-1}\) at redundancy \(r\). At even candidate length, the punctured length is odd, so the converse is exact via the ordinary parity extension. Shannon's distance-three budget gives the one even-length exception stated above. If an odd candidate fails, a length-\(n\) distance-three bank is available by Shannon's result (pad a shorter bank by repeated coordinates if needed); parity-extend it to \(n+1\). If the *even* candidate fails at the exceptional length, the construction in the final section gives the required odd length \(n+1\).

## Maximum odd zero-sum cap

For check rank \(r\ge8\), any odd-cardinality triangle-free, zero-sum column set has size at most \(5\cdot2^{r-4}-5\), and that ceiling is attained with full check rank.

Here is a proof of the exact **minus five**, beyond the density barrier for large binary sum-free sets (see the [classical result attributed to Davydov–Tombak and Clark–Pedersen](https://academic.oup.com/qjmath/article/75/3/1057/7732560), Theorem 1.2). Take a shortest odd zero-sum subset \(C\), of size \(\ell\ge5\). Every proper subset is independent: an odd dependence is forbidden by minimality, and a proper even dependence leaves a smaller odd dependence in its complement. Thus its span \(U\) has dimension \(\ell-1\), and vectors of \(U\) are uniquely represented by even subsets of \(C\). Two columns in the same \(U\)-coset must differ by a weight-two subset in that representation. Otherwise the complementary odd subset has size at most \(\ell-4\); together with the two columns (cancelling any repeats) this gives a smaller odd zero-sum subset. Translate one column of the coset to zero. Its other columns are pairwise intersecting two-subsets, hence a star or a triangle: if two distinct pairs intersect at one point, a third pair avoiding that point must be their other two endpoints, and then no fourth distinct pair can intersect all three. Each coset has at most \(\ell\) columns. For \(\ell\ge7\), the total bound \(7\cdot2^{r-6}\) is already smaller than the claimed ceiling.

It remains to take \(\ell=5\). Identify a complementary space with \(G=\mathbf F_2^{r-4}\). Each full fiber has five columns, necessarily a translate \(C+f(g)\) in \(U\) by the star characterization. One has \(C+C=U\setminus C\). Thus any fiber at \(g+h\) lies in \(C+f(g)+f(h)\) when \(g,h\) are full: otherwise it meets the sum of the two full fibers, contradicting triangle-freeness. This also proves \(f(g+h)=f(g)+f(h)\) whenever all three are full (the translate is unique by odd cardinality).

If the total odd size exceeded \(5|G|-5\), at most three fibers could be deficient. Every quotient label \(c\) is the sum of two full labels. The candidate \(f(v)+f(c+v)\) is independent of that choice: for another full pair \(w,c+w\), choose \(z\) with \(z,z+v,z+w,z+c\) all full. At most twelve of the at least sixteen labels are excluded. Additivity on triples shows both candidates equal \(f(z)+f(z+c)\). This defines a full extension \(\phi(c)\). Choosing \(z,z+c,z+c+d\) full proves \(\phi(c+d)=\phi(c)+\phi(d)\). Consequently the entire cap is contained in the linear shear of \(C\times G\). Pull back by that shear. The zero-sum condition in \(U\) forces the five populations over the elements of \(C\) to have the same parity, because the sole dependence in \(C\) is the full one. Since the total size is odd, all five populations are odd, so each omits at least one of the even number \(|G|\) of possible points. Contradiction.

## Realizing the allowable lengths

In \(C\times G\), put all nonzero points of \(G\) over four of the five elements, and any odd zero-sum subset of \(G\) over the fifth. In \(G\) every odd size from 1 to \(|G|-1\) admits a zero-sum subset: the dimension-two examples are zero alone and the nonzero triangle, then use an index-two subspace for sizes below half and complements for those above half. The constructed column set has zero sum, remains triangle-free, and has full rank (differences within a full nonzero fiber span \(G\), and all labels of \(C\) occur). This realizes all odd lengths from \(4|G|-3\) through \(5|G|-5\). At the minimal redundancy in the theorem, the odd candidate already exceeds \(4|G|+1\), so the range suffices.

The small odd candidates at \(r=4,6\) cannot work. At \(r=4\) the odd cap bound without the minus-five refinement is 5. At \(r=6\) the only odd candidate not immediately exceeding the coarse cap 20 is 19. It would have three full fibers in \(G=\mathbf F_2^2\), including zero. Extend the translates of the two nonzero full fibers linearly; their sum forces the deficient fiber into the corresponding translate of \(C\). The same odd-population argument rules out 19. Shorter odd lengths at \(r=6\) are available from the construction when needed for the *even-candidate* exception. In fact there \(r\) is odd and at least 5. At redundancy \(r+1\), take \(q=2^{r-3}\). The requested odd length \(2^{r-1}-1=4q-1\) lies in the construction's interval \([4q-3,5q-5]\).

The exact-versus-noisy atlas suggested distinguishing the digit code from the underlying carry. Three historical draws: [Lonely Runner parity pairing](https://github.com/eliottcassidy2000/math/blob/b332558f09d2043cdb554608c7b0a13ee74e1347/04-computation/lean/TournamentH7/TournamentH7/LRCParityPairing.lean) for the failure of an apparently harmless odd leftover; [graded ternary return](https://github.com/eliottcassidy2000/math/blob/09f359d9512d015d858ca97b9cd7633d8ae30a24/05-knowledge/results/ready_return_pentagon_20261103/ATLAS.md) for separating a quotient representative from which inverse lifts exist; [July cap envelope](https://github.com/eliottcassidy2000/math/blob/2a4d5355c89848b4d8dfa2ae6ba1113c2daf8827/01-canon/theorems/THM-755-capped-envelope-H-band.md) for distinguishing a coarse density ceiling from the attainable endpoint after a parity constraint. These draws do not equate the models. Euler's half-distance many-error result concerns a different distance regime.

## Replay of the column constructions

```javascript
const C=[1,2,4,8,15];
function oddZero(m,n){
 if(n%2!==1||n<=0||n>=2**m)throw Error([m,n]);
 if(m===2)return n===1?[0]:[1,2,3];
 const H=2**(m-1);if(n<H)return oddZero(m-1,n);
 const a=new Set(oddZero(m,2*H-n)); // recursion immediately switches to the lower half
 return Array.from({length:2*H},(_,i)=>i).filter(x=>!a.has(x));
}
function oddBank(r,n){
 const m=r-4,q=2**m,A=[];
 for(let j=0;j<5;j++){
  const tail=j<4?Array.from({length:q-1},(_,i)=>i+1):oddZero(m,n-4*(q-1));
  for(const t of tail)A.push(C[j]+16*t);
 }
 return A;
}
function weight(A){let x=0;for(const y of A)x^=y;return x;}
function check(A,r){
 const S=new Set(A);if(S.size!==A.length||S.has(0)||weight(A))throw Error("zero sum or repeated");
 const basis=Array(r).fill(0);
 for(let i=0;i<A.length;i++){
  let x=A[i];for(let j=i+1;j<A.length;j++)if(S.has(A[i]^A[j]))throw Error("triangle");
  for(let j=r-1;j>=0&&x;j--)if((x>>j)&1){if(basis[j])x^=basis[j];else {basis[j]=x;break;}}
 }
 if(basis.some(x=>x===0))throw Error("rank");
}
let checked=0;for(let r=6;r<=10;r++){const q=2**(r-4);for(let n=4*q-3;n<=5*q-5;n+=2){check(oddBank(r,n),r);checked++;}}
function cost(d){
 let r=1;while(d+r>2**(r-1))r++;
 const n=d+r;
 if(n%2===0)return n+(n===2**(r-1)-2?1:0);
 return n+(r<8||n>5*2**(r-4)-5?1:0);
}
console.log({checked,samples:[3,5,7,9,11,19,23,59,61,67,69].map(d=>[d,cost(d)])});
```
