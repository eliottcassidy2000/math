# The slowest Markov-bridge Pascal mask switches shape

The [Markov-bridge transfer](https://github.com/eliottcassidy2000/math/blob/97c3264e3b58f9e129d1707c2c74e4acda563d95/research/weil-terminal-gilbreath-markov-bridge-exact-rates.md) makes the worst-endpoint decay rate a maximum of spectral radii of named mask words. For a positive two-state chain with positive persistence 0<r<1 (r is the nontrivial eigenvalue) and stationary sign mean of magnitude c∈(0,1), this maximum switches between two explicit masks at terminal budget k=K/2+1, where K≥8 is dyadic. The result is about a Markov proxy, not actual-prime cancellation.

## Rearranging words at known weight

Let A=P and B=DPD, D=diag(1,−1), and use the reversible similarity to make A symmetric. Every positive two-state chain is reversible. Diagonalize A to diag(1,r). The leading unit eigenvectors of A and B have inner product of magnitude c (it is the stationary sign mean before taking absolute value). Choose the second coordinate's sign so that B has nonnegative off-diagonal; both its diagonal entries are positive. Its powers have nonnegative entries as well.

Fix alternating positive B-run lengths b_i, and vary the intervening A-run lengths a_i continuously among nonnegative numbers with fixed sum a, with A^x=diag(1,r^x). The trace of the word is a sum with nonnegative coefficients of exponentials r^(sum of chosen a_i), so is convex in the vector of A-run lengths. The trace is bounded by its value at one of the simplex vertices, which puts all A's together. By cyclicity of trace all those vertices give the same value, tr(A^a B^b) with b=sum b_i. All original words and their one-run comparison have determinant r^(a+b) and nonnegative trace; for positive determinant, spectral radius is constant on 0≤trace≤2 sqrt(det), then increases. This proves that at fixed counts the single contiguous run attains the maximum spectral radius.

For the one-run word of length K with b ones its trace is

    c²(1+r^K) + (1−c²)(r^b+r^(K−b)).

As b increases from 1 to K/2, this decreases. In a full Pascal bank the slowest mask is therefore a singleton (or complement); in a one-short bank all even masks occur, so a contiguous pair attains it.

## Exact switch at k=K/2+1

Put j=K/2. The admissible masks are exactly duplicated j-bit words u|u and words with complementary halves u|not-u. Indeed the low Pascal rows j,…,2j−1 repeat the whole smaller Pascal basis in both halves, and row j−1 flips exactly the first half. The complementary-half words all have weight j, so their best is the single half-block 0^j1^j. A duplicated nonconstant word has trace coming from the square of its half-word matrix. Maximizing the spectral radius of the half word therefore gives a singleton repeated after j positions, (0^(j−1)1)^2. No other masks need to be tested.

To compare the two candidate traces, write z=c². The half-block gives 2r^j + z(1−r^j)². The repeated singleton gives

    [z(1+r^j)+(1−z)(r+r^(j−1))]² − 2r^j.

Subtracting the first trace from the second factors as

    (1−z)[(r−r^(j−1))² − z(1−r)²(1−r^(j−1))²].

The half-block has trace strictly greater than 2r^j, so trace comparison here really decides the spectral comparison. Thus the half-block wins for

    r(1−r^(j−2))/[(1−r)(1−r^(j−1))] < c,

and the repeated singleton wins for the reverse inequality. The quotient is r(1+r+…+r^(j−3))/(1−r^(j−1)), strictly increasing from 0 to infinity for j≥4, so the switch is unique. At K=8 and c=3/5 it lies between r=2/5 and r=1/2. The first spectral mode is not determined by Hamming weight or number of runs alone across transition parameters.

Three archive transfers: [Euler's prefix masks](https://github.com/eliottcassidy2000/math/blob/4206fd3d5f0aab6386715887916e854de0cdfed4/research/euler-gilbreath-terminal-parity-telescoping-mode.md#exact-leading-constant-for-weak-homogeneous-bias) identify minimal run boundaries in the iid-color model; the [two-tree ring mixture](https://github.com/eliottcassidy2000/math/blob/051252168dc3aba68147f6193fb52f396eaf91ee/research/weil-ferromagnetic-ring-distance-and-two-tree-mixture.md) suggests keeping both ways to cut a cycle; the [two-block residue control](https://github.com/eliottcassidy2000/math/blob/88bfe59713be9db3a2cebd1234043ab6991a6180/research/hadamard-gilbreath-asymmetric-markov-two-block-seam-law.md) shows a separate situation where separation rescales, rather than changes, the leading shape.

## Integer replay for c=3/5

```js
function bank(K,k){const b=Array.from({length:k},(_,j)=>Array.from({length:K},(_,v)=>((v&(K-k+j))===v?1:0)<<v).reduce((a,b)=>a|b,0));return Array.from({length:1<<k},(_,m)=>b.reduce((x,w,j)=>m>>j&1?x^w:x,0));}
function mul(a,b){return [a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];}
function trace(K,w,p,q){p=BigInt(p);q=BigInt(q);const A=[25n*q,0n,0n,25n*p], B=[9n*q+16n*p,12n*(q-p),12n*(q-p),16n*q+9n*p];let M=[1n,0n,0n,1n];for(let i=0;i<K;i++)M=mul(M,w>>i&1?B:A);return M[0]+M[3];}
let count=0;
for(const K of [8,16])for(const [p,q] of [[1,20],[1,5],[2,5],[1,2],[2,3],[3,4],[9,10]]){
 const j=K/2,block=(1<<j)-1,sep=1|(1<<j),T=w=>trace(K,w,p,q),best=T(block)>T(sep)?T(block):T(sep);
 for(const w of bank(K,j+1))if(w!==0&&w!==(1<<K)-1){if(T(w)>best)throw Error("mask");count++;}
 const x=BigInt(p),y=BigInt(q),J=BigInt(j);
 const N=5n*x*(y**(J-2n)-x**(J-2n))*y, D=3n*(y-x)*(y**(J-1n)-x**(J-1n));
 if((T(sep)>T(block))!==(N>D))throw Error("crossover");
}
console.log(count);
```
