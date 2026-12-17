# Two errors genuinely cost more for XOR banks at mod 64

Use the pinned depth-eight, exact-terminal audit of [Gauss's two-error note](https://github.com/eliottcassidy2000/math/blob/022d8d74e024ad02174e8f7cba51419e7e16e5ea/research/gilbreath-depth-eight-pooled-two-error-nadler-octacode-optima.md). The terminal prime is known only to the decoder; source words may skip primes. Two wrong output reports require distance 5 on conflicting differences, and adding one flagged erasure requires distance 6.

**At input mod 64 (or mod 32), the conflict set contains every nonzero vector in a five-dimensional linear subspace.** In the usual packed coordinates a basis is

    mod 64: 26624 7168 1024 160 1
    mod 32:  2048 1792  256 1360 1

Thus any XOR bank restricts to an ordinary binary linear code of dimension five and the required minimum distance. Neither [12,5,5] nor [13,5,6] exists. Along with the established 13- and 14-report constructions, this proves that the **mod-64 linear optima are 13 for two wrong, and 14 for two wrong plus an erasure**, one more than the nonlinear optima in both cases. The same lower bounds apply at mod 32; they do not alone supply matching mod-32 upper bounds.

## Short linear-code argument

A binary linear [12,5] code of distance at least five must have a weight-five word w: distance six already violates Griesmer. Puncture the five coordinates supporting w. The residual dimension is four, since the kernel of puncturing is precisely ⟨w⟩. Its distance is at least three: of the two lifts of a nonzero residual word, one has at most two ones on those five coordinates. The residual [7,4,3] code is the Hamming code, since its parity-check columns have to be all seven distinct nonzero triples. Its even subcode has dimension three and seven nonzero words of weight four. Its odd coset has seven words of weight three and the all-one word (the seven three-term zero sums are the Fano lines).

Give each residual word its unique lift whose five punctured coordinates have even parity. This makes a linear lift, and the five-coordinate projection is injective on the even residual subcode, since a nonzero even residual has weight four and cannot lift with those coordinates all zero. Hence the eight odd residuals project into a three-dimensional affine flat in the four-dimensional even-weight subspace of F₂^5. The seven weight-three residuals must project to weight two: both lifts need weight at least five, with allowable five-coordinate weights 2 and 3, and the selected lift is even. But every affine hyperplane of the even-weight subspace is given by fixing parity on a subset of size one or two (use its complement if necessary). It contains at most six weight-two vectors, a contradiction. Puncturing any coordinate of a linear [13,5,6] would give a [12,5,≥5], also impossible.

## Further restriction at mod 32

An optimal clean mod-32 bank has rank six on the conflict span, as in [the kernel census](https://github.com/eliottcassidy2000/math/blob/f38b62da95acd44db1835e5059c07df7cd133ce4/research/gilbreath-depth-eight-shared-xor-certification-and-one-error.md). In *every* clean rank-six quotient all nonzero directions are forbidden: a missing direction could be added to the kernel, producing rank five. Therefore a rank-six two-error bank of length 13 would have to be an ordinary linear [13,6,≥5]. Distance six is excluded by Griesmer, and residualizing a weight-five word leaves [8,5,≥3], impossible by the sphere bound (32×9>256). Puncturing similarly rules out [14,6,≥6]. So an optimal-length mod-32 solution needs rank at least seven; a minimum-rank clean encoder followed by an ordinary linear outer code cannot attain either target.

## Flat verification

```js


function prime(n){for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>=2;}
function edge(c,x){let a=[x];for(const y of c)a.push(Math.abs(a.at(-1)-y));return a;}
function next(c){let S=new Set([1]);for(const c0 of [...c].reverse()){let N=new Set;for(const s of S){N.add(c0+s);if(c0>=s)N.add(c0-s);}S=N;}return [...S].filter(x=>x>c[0]&&prime(x));}
let A=[{a:[2],c:[2]}];for(let j=0;j<7;j++)A=A.flatMap(({a,c})=>next(c).map(x=>({a:[...a,x],c:edge(c,x)})));
const bp=(a,bits)=>[5,6,7].reduce((m,j,i)=>m|((a[j]>>1&((1<<bits)-1))<<(bits*i)),0);
const ends=[...new Set(A.flatMap(o=>next(o.c)))].sort((a,b)=>a-b);
function D(bits,eps=ends){
 const V=new Set;let pairs=0;
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)
 if(eps.some(p=>p>A[i].c[0]&&p>A[j].c[0]&&((edge(A[i].c,p).at(-1)===1)!==(edge(A[j].c,p).at(-1)===1)))){
  V.add(bp(A[i].a,bits)^bp(A[j].a,bits));pairs++;
 }return [V,pairs];
}


for(const [bits,B] of [[4,[2048,1792,256,1360,1]],[5,[26624,7168,1024,160,1]]]){
 const [U]=D(bits);let X=[0];for(const b of B)X=X.concat(X.map(x=>x^b));
 if(new Set(X).size!==32||X.slice(1).some(x=>!U.has(x)))throw Error("flat");
}
```
