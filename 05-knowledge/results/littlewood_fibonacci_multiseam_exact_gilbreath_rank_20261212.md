# Exact phase loss across several Fibonacci seams

[Euclid's Fibonacci–Ferrers seam](https://github.com/eliottcassidy2000/math/commit/7c0fcb7b19d12193ebfa609d611fbfc116907003) keeps one relative complement bit across a single cut in a binary Gilbreath strip. Several cuts need not keep independent bits at a fixed depth. Here is a count for **any** contiguous partition and depth, with a rank recursion that uses unions and actual intersections of the two address halves.

Split N tape positions into B nonempty consecutive blocks. Compare two tapes which differ only by an independent complement on each whole block, with one global complement invisible. Inside the 0/2 Gilbreath strip, division by two makes the difference between their depth-h outputs the linear map D^h on the piecewise constant phase word, where D is the binary adjacent-XOR derivative. Outputs use only the N−h windows wholly inside the tape. This counts visibility of block complements, not how many compared tapes additionally satisfy the Zeckendorf no-adjacent-ones condition.

## Every depth: Pascal row recursion

For 1<=h<=N let I contain i in {0,...,N−2} such that i and i+1 lie in the same block. Write M for the matrix of rows i in I and columns j=0,...,h−2 with entries binomial(i,j) mod 2. Then the number of recoverable independent phase bits is
```
rank = B - h + rank_F2(M).
```
In particular each phase response in the image has exactly 2^(h−rank(M)) preimages when counting all B phase bits, or half as many after factoring out global complement.

Indeed D^h x=0 has the initial h values free by solving the successive equations for their final positions. Its basis consists of x_i=binomial(i,j) mod 2, 0<=j<h: Pascal makes D lower the index by one, and the first h values of the basis form a unit triangular block. The within-block requirement D x_i=0 at i in I imposes exactly M on the nonconstant coefficients. Subtract the resulting kernel dimension from B.

For any selected rows R in 0,...,2s−1 with s a power of two, let A be the rows in the lower half and C the rows in the upper half after subtracting s. Let r(R,k) denote the rank on the first k Pascal columns. With the recursion on the smaller chart understood,
```
k <= s: r(R,k) = r(A union C,k).
k >  s: r(R,k) = |A union C| + r(A intersection C,k-s).
```
For the first formula, the columns ignore the high bit. For the second, take one representative of each low address. These rows are independent on the first s columns (the full smaller Pascal matrix is invertible). Subtract the two rows at each repeated low address to get zero in the first s columns and exactly the smaller upper-right row thereafter. This explains why a projected count for each half does not suffice; the actual intersections, not just ranks of the two halves, drive the recursion.

## Dyadic depth: a seam-count rule on a cycle

If h is a power of two, D^h x_i=x_i XOR x_(i+h). Thus each observed equation matches two positions of the same residue mod h. Collapsing each such chain leaves the h residues. Being in the same physical block then joins consecutive residues wherever their positions are consecutive inside the block. This is the cyclic graph on residues with an edge deleted at residue r exactly when **all** physical occurrences of that adjacency are seams (count an absent adjacency as deleted). Let d be the number of deleted cyclic edges. Its component count is max(1,d). Thus the phase rank at dyadic h is B−max(1,d). For h=1 the rule reads B−1 directly.

## The 89-address image

Refine the pictured split 55+34 once on each side to block lengths 34,21,21,13. Only three relative phase bits are present. The exact ranks across all depths are
```
depths 1–63 : 3
depth 64    : 2
depths 65–80: 1
depths 81–89: 0
```
At 64 the seam between the first two blocks and that between the second and third occupy unique residue adjacencies, giving the two deleted edges. The last seam is paired with an ordinary interior adjacency at the same residue, so it does not delete its cyclic edge. At 81 there are still eight observable windows, but the entire block-phase information has vanished. This is a finite linear statement inside the binary strip, not a claim that the prime trajectory enters that strip.

The replay compares the recursion with direct XOR dynamics over all contiguous partitions through length ten, at all positive depths, then checks every depth of the pictured refinement.

```js
function rk(R,k,w){
 if(!k||!R.size)return 0;
 if(w===1)return 1;
 const h=w/2,A=new Set,B=new Set;
 for(const x of R)(x<h?A:B).add(x%h);
 const U=new Set([...A,...B]);
 if(k<=h)return rk(U,k,h);
 const I=new Set([...A].filter(x=>B.has(x)));
 return U.size+rk(I,k-h,h);
}
function phaseRank(L,h){
 const n=L.reduce((a,b)=>a+b,0);
 if(h<1||h>n)throw Error("invalid depth");
 const I=new Set;let o=0;
 for(const l of L){for(let j=0;j<l-1;j++)I.add(o+j);o+=l;}
 let w=1;while(w<n)w*=2;
 return L.length-h+rk(I,h-1,w);
}
function brute(L,h){
 const n=L.reduce((a,b)=>a+b,0),T=Array.from({length:n},()=>0n);
 for(let j=0,i=0;j<L.length;j++)for(let k=0;k<L[j];k++,i++)T[i]=1n<<BigInt(j);
 for(let t=0;t<h;t++){for(let j=0;j+1<T.length;j++)T[j]^=T[j+1];T.pop();}
 const P=new Map;
 for(let x of T)while(x){const b=x&-x;if(P.has(b))x^=P.get(b);else{P.set(b,x);break;}}
 return P.size;
}
function test(L,h){const a=phaseRank(L,h),b=brute(L,h);if(a!==b)throw Error(JSON.stringify({L,h,a,b}));return a;}
let checked=0;
for(let n=1;n<=10;n++)for(let m=0;m<2**(n-1);m++){
 const L=[1];for(let j=0;j<n-1;j++)if(m>>j&1)L.push(1);else L[L.length-1]++;
 for(let h=1;h<=n;h++){test(L,h);checked++;}
}
let runs=[];
for(let h=1;h<=89;h++){const r=test([34,21,21,13],h);if(runs.at(-1)?.[2]===r)runs.at(-1)[1]=h;else runs.push([h,h,r]);}
console.log({checked,runs});
```
