# Two holes in a Hamming book force exactly one extra cycle cut

Take r≥3, n=2^r−1, K=2^(n−r), and the simple cycle of length K−2. In the [fixed pooled-cut model](https://github.com/eliottcassidy2000/math/blob/ca9cfcb702ba24ac6b946fed9a830feec6f42d28/research/moore-shared-edge-free-cut-decoder-hamming-seven.md), under the promise of zero or two marked edges and at most one incorrect report, the exact number of distinct fixed cuts is **n+1**. In particular C14 takes eight and C2046 takes sixteen. This resolves the missing length in the [shortened Hamming interval construction](https://github.com/eliottcassidy2000/abstract-structures/blob/35b6eae5af858af1722ef01ccd2d1a680d8509ea/concepts/cut-codes/moore-cycle-hamming-length-intervals.md) at perfect Hamming lengths. It does not claim the answer for every shortened length.

## Lower bound: impossible hole weights

If n cuts worked, their K−2 edge words would have pairwise minimum distance at least three and total XOR zero. A shorter bank can be padded with zero bits for this contradiction. By the [Hamming sphere argument](https://zoo.cs.yale.edu/classes/cs323/doc/Hamming.pdf), their radius-one balls are disjoint; their complement has exactly 2(n+1) distinct words. Let t be the count of codeword ones in any coordinate. Closure makes t even. The number of ones in that coordinate among the uncovered words is
```
2^(n−1) − ((K−2)+(n−1)t) = 2 + (n−1)(K/2−t).
```
The left side lies between zero and 2(n+1), and K/2−t is even. Since n≥7, the only possibilities are 2 and 2n. Complement coordinates independently to make every hole column have exactly two ones. The hole words then have total Hamming weight 2n. But even the lightest 2n+2 distinct n-bit words have weight at least n+2(n+1)=3n+2: there is at most one zero word and at most n unit words. Contradiction. In particular no classification of nearly perfect codes is needed.

## Upper bound: patch one eight-coordinate flat

Index n+1 coordinates by the elements of F₂^r. Use the even code of zero XOR syndrome (the syndrome takes the XOR of the coordinate *indices* in the support). Its dimension is (n+1)−r−1 and its minimum distance is four, since no two different indices have zero XOR. Its K words have total XOR zero by linearity and dimension at least two.

Let A be the first eight coordinates, a three-dimensional linear subspace. Remove the 16 codewords supported in A and replace with the following 14 local words, written in decimal under the indexing 0,…,7:
```
0, 7, 248, 206, 227, 170, 181, 150, 155, 255, 102, 84, 62, 51
```
They have zero XOR and pairwise distance at least three; every even local replacement has index syndrome zero. No retained original word has exactly one nonzero coordinate outside A, since its syndrome cannot be canceled inside A. If it has exactly two outside, its inside part is even with nonzero syndrome (the outside indices are distinct); it cannot equal the inside replacement, which is either odd or even with zero syndrome. Thus each cross distance is at least three. Three or more outside coordinates already suffice. Both the removed and inserted local books have zero aggregate XOR, so the resulting book does too.

Put the new words around the cycle as edge signatures and take cumulative XOR for vertex labels. For r=3 the explicit replacement's coordinate columns are nonzero and distinct. For r≥4 the retained words span the original full code: if v was removed, write it as w+(w+v) with any retained w; both have the same nonempty outside support. Coordinate forms on the original code are nonzero and distinct, since a two-dimensional affine flat gives a codeword through any given coordinate that can avoid any other given coordinate. These forms stay nonzero and distinct on the retained words, hence on their integrated vertex cuts. The construction never treats an edge syndrome as a direct arithmetic table read. A Moore-57 candidate has many coupled pentagons and this single-cycle theorem does not shorten its global bank.

## Replay

```js
const local=[0,7,248,206,227,170,181,150,155,255,102,84,62,51];
const xor=A=>A.reduce((a,b)=>a^b,0);
function pop(x){let t=0;for(;x;x&=x-1)t++;return t;}
function syndrome(x,n){let s=0;for(let j=0;j<n;j++)if(x>>j&1)s^=j;return s;}
function book(r){
 const n=1<<r,A=[];
 for(let x=256;x<1<<n;x++)if(!(pop(x)&1)&&syndrome(x,n)===0)A.push(x);
 return [...local,...A];
}
for(const r of [3,4]){
 const n=1<<r,A=book(r);
 if(A.length!==2**(n-r-1)-2||xor(A)!==0||new Set(A).size!==A.length)throw Error("size/closure");
 if(A.some((x,i)=>A.slice(i+1).some(y=>pop(x^y)<3)))throw Error("distance");
 const columns=Array.from({length:n},(_,j)=>A.map(x=>x>>j&1).join(""));
 if(new Set(columns).size!==n||columns.some(s=>!s.includes("1")))throw Error("distinct cuts");
}
if(local.some(x=>!(pop(x)&1)&&syndrome(x,8)!==0))throw Error("bad patch");
```
