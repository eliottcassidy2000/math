# Unique sparsest plateau ancestors at every intermediate depth

The [width-h sparse inverse](https://github.com/eliottcassidy2000/math/blob/76dc18a385d5ab62547d4deac5648f0278888280/research/weil-gilbreath-plateau-unique-minimum-binary-ancestor.md) gives the unique minimum at h−1 and h−2 backward folds. Here is the exact answer for **every** number of backward folds between 0 and h−1, with an integral weight certificate for the finite boundary.

Let h be a power of two, m≥1, and y=(0,1,…,1) of length mh+1. Let Δ be adjacent XOR. Take s in 1,…,h and r=s−1. Among all x with Δ^(h−s)x=y, there is exactly one of minimum weight. Its marks are

    jh − a,   1 ≤ j ≤ m and a a binary submask of r.

Its weight is **m · 2^popcount(r)**. The cases r=0,1 give isolated marks and pairs. At r=2 the two marks are two places apart, not adjacent. This identifies the whole Pascal pattern in the ancestry, not only the first two slices.

## Proof by period weight and a separate boundary charge

Start with the isolated marks at jh and apply Δ^r. The dyadic Pascal stencil gives the displayed reference x₀, and composition gives the target. All supports are disjoint and stay in the valid index range. A difference K of two ancestors satisfies Δ^(h−s)K=0. Applying Δ^s gives Δ^hK=0, hence K_i=K_(i+h) wherever both occur. Encode one period by the polynomial K(X) of degree less than h. The cyclic kernel condition is exactly divisibility by (1+X)^s: X^h−1=(X+1)^h, and cyclic adjacent XOR is multiplication by (1+X) times a unit shift. This equivalence uses that the output spans at least a whole period, so the finite tests see all cyclic residues. Conversely a period polynomial with that divisibility is a legal kernel word.

Write S(X) for the reference pattern in one repeated block, including the mark at residue zero. It is a cyclic shift of (1+X)^r, so it has multiplicity exactly r at 1. For every legal K, S+K has the same exact multiplicity r. The following elementary weight bound is useful: a binary polynomial of degree less than h with exact multiplicity r at 1 has weight at least 2^popcount(r). To prove it, write P=A+X^(h/2)B. If r<h/2, then A+B has exact multiplicity r and its weight is at most the weight of P. If r≥h/2, then A=B and P=(1+X)^(h/2)B, so its weight is twice that of B. Induction proves the bound, including the case h=1.

The actual input has (m+1)h−s+1 cells, not a circular word. One can group m copies of each residue starting at index 1; these full copies have reference value S. The extra occurrence of each position r'=0,…,h−s is a reference zero: position 0 for residue 0 and the occurrences after mh for the others. Hence the exact candidate weight is

    m · wt(S+K) + #{ i in [0,h−s] with K_i=1 }.

The first term is at least the reference weight. Equality of the total requires K to vanish on [0,h−s]. The remaining s−1 residue positions form a contiguous tail. A nonzero polynomial supported there factors as a power of X times a nonzero polynomial of degree at most s−2; it cannot have multiplicity s at 1. Thus K=0. This is the [marked integral-lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) principle in a finite Pascal setting: the cyclic weight estimate alone does not certify uniqueness; the marked boundary does.

## Actual prime packet

The [depth-127 census](https://github.com/eliottcassidy2000/math/blob/2758ec8d8e9e03670d844b5ec20521a2bb364256/research/littlewood-gilbreath-odd-divisibility-runs-actual-primes-1e9.md) supplies the sixteen 13s. Independent trial division and integer folds check every depth 120,…,127. The depth-120 row is 1+13x₀. At every subsequent depth the row is 13 times its unique minimum binary pattern. This solves the inverse problem **within the stated two-level model**, not the frequency of its realizations in primes or the leading-column conjecture.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function fold(A,n){while(n--)A=A.slice(1).map((x,i)=>x^A[i]);return A;}
for(const h of [2,4,8,16])for(let s=1;s<=h;s++)for(const m of [1,2]){
 const r=s-1,N=(m+1)*h-s+1,t=Array.from({length:m*h+1},(_,i)=>+(i>0));
 const X=Array(N).fill(0);
 for(let j=1;j<=m;j++)for(let a=r;;a=(a-1)&r){X[j*h-a]=1;if(!a)break;}
 if(fold(X,h-s).join()!==t.join())throw Error("reference");
 let compatible=0,nmin=0,weight=Infinity;
 for(let k=0;k<1<<h;k++){
  const u=Array.from({length:N},(_,i)=>k>>(i%h)&1);
  if(fold(u.slice(0,2*h-s),h-s).some(Boolean))continue;
  const z=X.reduce((w,a,i)=>w+(a^u[i]),0);
  if(z<weight){weight=z;nmin=0;}if(z===weight)nmin++;compatible++;
 }
 if(compatible!==2**(h-s)||nmin!==1||weight!==m*2**pop(r))throw Error("sparse decoding");
}
const primes=[];
for(let p=464298727;p<=464301349;p+=2){
 let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break;}if(ok)primes.push(p);
}
let A=primes.slice(1).map((p,i)=>(p-primes[i])/2);
for(let n=0;n<=127;n++){
 if(n>=120){
  const r=n-120,B=Array((2+1)*8-r).fill(0);
  for(let j=1;j<=2;j++)for(let a=r;;a=(a-1)&r){B[j*8-a]=1;if(!a)break;}
  if(A.join()!==B.map(v=>13*v+Number(n===120)).join())throw Error("prime packet");
 }
 A=A.slice(1).map((p,i)=>Math.abs(p-A[i]));
}
```
