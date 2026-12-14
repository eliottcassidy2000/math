# Transitive reversal delay is a Littlewood-polynomial extremal problem

Take a labeled transitive old tournament on n vertices, oriented i→j for i<j, and one marked newcomer whose fixed binary contact word is x. Compare the reciprocal characteristic polynomial before and after reversing the entire **old** tournament. This specializes [Noether's odd-skew moment criterion](https://github.com/eliottcassidy2000/math/commit/8541296340091eeae4985caffe2813a97130810f) and separates ordinary spectra from the [unsigned cycle record](https://github.com/eliottcassidy2000/abstract-structures/commit/977c939f6bf3fc8a091db19ea893149531fcadac).

## The exact dictionary

Index x from 0 to n−1 and set
    P(q)=sum_i (x_i−x_(n−1−i)) q^i.
Then the **difference of reciprocal characteristic polynomials** is z² P(1+z). In fact the old adjacency A is strictly upper triangular, det(I−zA)=1, and component i of (I−zA)^(-1)1 is (1+z)^(n−1−i), by counting increasing paths from i (choose the rest of the vertices). The transposed inverse gives (1+z)^i. The Schur-complement difference is −z² xᵀ((I−zA)^(-1)−(I−zAᵀ)^(-1))1, giving the formula.

Every ternary polynomial in {-1,0,1} with coefficient antisymmetry around index (n−1)/2 occurs: one chooses the two bits separately in each mirror pair. Exact spectral invisibility is precisely palindromicity of x, with 2^ceil(n/2) contact words. A mixed word of weight w still changes exactly w(n−w) labeled cyclic-triple flags: reversal changes the flag for each pair with opposite contacts, and nowhere else. Thus even order n divisible by four allows a palindromic half-weight contact with n²/4 changed triple flags and no spectral change.

For nonzero P, the first changed coefficient is at degree 2+ord_1 P. Antisymmetry makes the order odd: e^(-(n−1)u/2)P(e^u) is odd in u and u↦e^u−1 preserves vanishing order. In particular there are no even first-detection degrees.

## How large can the delay be?

An elementary lower bound is (2√(log 2)−o(1))√(n/log n) for the maximal vanishing order. Choose one index i from each of m=floor(n/2) mirror pairs. A subset of these m slots is assigned the tuple of sums of
    b_j(i)=binom(i,2j+1)−binom(n−1−i,2j+1),   0≤j<k.
The number of tuples is at most the product over j of (1+m binom(n−1,2j+1)); each coordinate is integral and its range has that width. Its log is at most k² log(n/k)+O(k²+k log n), using the factorial in each binomial coefficient. For k<c√(n/log n) with fixed c<√(log 2) this is less than m log 2 for large n. Two distinct subsets give equal tuples, and their difference gives a **nonzero** antisymmetric ternary polynomial. The binomial differences are a triangular basis for the odd centered polynomials through degree 2k−1, so the resulting P vanishes to order at least 2k+1. More explicitly, b_j is an odd polynomial in i−(n−1)/2 of degree 2j+1 and nonzero leading coefficient; even centered moments vanish automatically by antisymmetry.

The upper bound is O(√n): remove all leading zero powers from P to make its constant coefficient ±1; then use [Borwein–Erdélyi–Kós, The multiplicity of the zero at 1 of polynomials with constrained coefficients](https://doi.org/10.4064/aa159-4-7), with L=1. The theorem only supplies the upper bound for this integer alphabet, not its real-coefficient lower bound. In fact the anti-reciprocal constraint does not change the unrestricted ternary problem beyond a factor two in required length: from a ternary F supported in the first floor(n/2) slots, F(q)−q^(n−1)F(q^(-1)) is a nonzero legal P with at least the same multiplicity, because the two supports are disjoint. Thus the remaining asymptotic gap is the familiar constrained-polynomial one; no sharp asymptotic is claimed.

**Explicit alternative.** For every odd k, the Prouhet–Thue–Morse product ∏_(j=0)^(k−1)(1−q^(2^j)) has the required coefficient antisymmetry at n=2^k. Taking the contact bit to be 1 on its +1 coefficients yields first discrepancy degree k+2, with exactly n²/4 changed labeled cyclic triples. Multiplying by q or padding mirror slots gives the expected trivial embeddings; the pigeonhole bound is stronger asymptotically for delay.

## Exact small minima in the transitive family

| first changed degree | least old order | contact word, first vertex first | difference coefficient |
|---:|---:|---|---:|
| 3 | 2 | 01 | 1 |
| 5 | 7 | 1000110 | −6 |
| 7 | 16 | 0110000011100001 | 120 |
| 9 | 31 | 1000011001000000111000100000110 | −6720 |

The proof of these minima enumerates signed choices on half of the mirror pairs at a time. For a first discrepancy k=2j+3 it matches the first j odd centered moments, then demands a nonzero next moment. At most two distinct next-moment values need keeping for each lower-moment key: if two are present, at least one avoids the forbidden cancellation. All arithmetic in the meet-in-the-middle is exact within IEEE integer precision for these sizes; the coefficients themselves are checked with BigInt. These are minima **among transitive old tournaments**, not across general tournaments.

```js

function find(n,k){
 const m=Math.floor(n/2),h=Math.floor(m/2);
 const d=Array.from({length:m},(_,i)=>n-1-2*i);
 const W=d.map(x=>Array.from({length:k+1},(_,j)=>x**(2*j+1)));
 function enumAt(a,b,visit){
  const p=Array(k+1).fill(0), c=[];
  function rec(i){
   if(i===b)return visit(p,c);
   for(let x=-1;x<=1;x++){
    for(let j=0;j<=k;j++)p[j]+=x*W[i][j];
    c.push(x);
    const z=rec(i+1);
    c.pop();
    for(let j=0;j<=k;j++)p[j]-=x*W[i][j];
    if(z)return z;
   }
  }
  return rec(a);
 }
 const left=new Map();
 enumAt(0,h,(p,c)=>{
  const key=p.slice(0,k).join(",");
  const L=left.get(key);
  if(!L)left.set(key,[[p[k],[...c]]]);
  else if(L.length===1&&L[0][0]!==p[k])L.push([p[k],[...c]]);
 });
 return enumAt(h,m,(p,c)=>{
  const L=left.get(p.slice(0,k).map(x=>-x).join(","));if(!L)return;
  const l=L.find(e=>e[0]+p[k]!==0);if(l)return [...l[1],...c];
 });
}

const targets=[2,7,16,31];
for(let k=0;k<targets.length;k++){
 const n=targets[k];
 for(let j=2;j<n;j++)if(find(j,k))throw Error("nonminimal");
 const c=find(n,k);if(!c)throw Error("no witness");
 const a=Array(n).fill(0); for(let i=0;i<c.length;i++){a[i]=c[i];a[n-1-i]=-c[i];}
 const bin=(n,k)=>{let z=1n;for(let j=1;j<=k;j++){if(j>n)return 0n;z=z*BigInt(n-j+1)/BigInt(j);}return z;};
 const coeff=j=>a.reduce((u,v,i)=>u+BigInt(v)*bin(i,j),0n);
 for(let j=0;j<2*k+1;j++)if(coeff(j))throw Error("early discrepancy");
 if(coeff(2*k+1)!==[1n,-6n,120n,-6720n][k])throw Error("coefficient");
}

```


## The same polynomial measures an exponential Hamiltonian-path gap

Let F_A(z) denote the reciprocal characteristic polynomial after adding the newcomer to the transitive core A, and H_A the full Hamiltonian-path count. Then
    H_A = 1 + F_A(-1) - F_A(1).
Here is a direct proof that keeps the integer path interpretation. Put
    N_10 = number of consecutive (1,0) pairs in x,
    S = sum_{j<i} x_j (1-x_i) 2^(i-j-1).
All directed cycles contain the newcomer. A cycle is determined by its first old site j, last old site i, and a subset of the intermediate sites in increasing order. Thus 1−F_A(1)=S, and F_A(-1) counts just 1+N_10 in the signed expansion: explicitly F_A(z)=1−z³ sum_{j<i} x_j(1−x_i)(1+z)^(i−j−1).

For a spanning path with the newcomer internal, call i the last old vertex before it and j the first after it. If i>j the same 2^(i−j−1) choices appear, now as arbitrary side assignments of the internal interval. If i<j the only possibility is j=i+1, a consecutive (0,1) pair. Paths with the newcomer at either end contribute x_0+1−x_(n−1). The (0,1) count minus N_10 is x_(n−1)−x_0, hence H_A=1+N_10+S, as asserted.

Using the spectral difference gives the bridged evaluation:
    H_A - H_(A^T) = P(0) - P(2).
If P is nonzero this cannot vanish: remove the constant coefficient and use dominance of the highest power of 2 over the sum of all smaller positive powers. This proves exact agreement of the path count iff the word is palindromic, for this converse-pair model, even though low-degree spectral coefficients may agree for a long time.

The degree-nine contact at n=31 above gives **701434217 and 385194691** spanning paths, difference 316239526 (hence spectral agreement through degree eight can miss over 316 million paths). The Prouhet family gives unbounded delay and exponential gap in one and the same family. For odd k and n=2^k, P(0)=1 and P(2)=−product_{j<k}(2^(2^j)−1), so
    |H_A − H_(A^T)| = 1 + 2^(n-1) product_{j<k}(1−2^(-2^j)).
The product tends to a strictly positive constant, while the first spectrum difference remains at degree k+2. The counts are ordinary integers for actual tournaments; this does not establish anything about which of them have a Collatz descent.
