# Exact pinned-wall reconstruction width for every modulus

[Euler's dyadic overflow theorem](https://github.com/eliottcassidy2000/math/blob/3c3eb8e234a99e333c287c909e6d9cd8646590f2/research/gilbreath-dyadic-strip-sharp-width-and-first-overflow-bit.md) gives a lower bound for general moduli. This attains it for every modulus, even with strictly increasing integer inputs starting 2,3 (equivalently, positive top gaps, all even after the initial 1). The lower bound and examples concern a wall already pinned to 1, not a way of predicting the next wall value.

Let M≥2. For M=2 the first ambiguous off-wall column is J=1. For M>2 set
```
B = lcm(2, M/gcd(M,2)),
J = 1+ceil(log2 B).
```
The full mod-M chart and the pinned wall determine the first J−1 columns exactly. In column J the downstream parent in any first ambiguity must be precisely B, apart from M=2 where it is the wall entry 1. This follows from the inverse choices A±b (the minus choice requires A≥b), the bound b≤2^(j−1), and the condition that b be positive even with M|2b for j≥2. At j=J, 2B exceeds the bound, so the first parent size is exact, not just a divisibility class. Equivalently, when parity is already given, the effective modulus is lcm(M,2). At first ambiguity, M=2 has parent 1 as claimed.

## An edge walks through every parity-allowed value

Fill a triangular chart by inverse plus on every cell *except* its rightmost sloping edge. At column i the next edge value x_i can be either 2^(i−1)±x_(i−1); the inward parent is maximal. Starting x_0=1, this reaches every even integer in [0,2^i], by induction: from the next desired value x_i go backward to |x_i−2^(i−1)|. Thus set x_(J−1)=B (set it to 1 if M=2). The final edge choices are P−B and P+B with P=2^(J−1). They have the same residue mod M. All earlier values coincide. The resulting full triangular charts are legal and their first exact disagreement is in column J.

If B<P, both terminal top gaps are positive, and all other top gaps are powers of two. If B=P, add one extra wall row at the top, shifting all earlier rows down one, and invert by plus on that extra row. The only new differing entry is its last gap, namely 2^J+(P±B), which is positive in both arrays; its residues still match. Summing gaps from initial integer 2 gives the required strictly increasing odd-tail tapes. The minimum number of **top gaps** needed is J+1 if B<P and J+2 if B=P: any smaller triangle has no column J; in the saturated case the only column-J site at size J+1 is a top gap and a collision is always 0 versus 2^J. M=2 uses B=P=1. For example M=5 gives J=5 and positive tapes already with six gaps. For M=8, J=3 and four gaps cannot witness ambiguity without a zero gap, whereas five suffice. These tapes need not consist of primes. They need not share a longer true prime prefix; comparison signs are not equated at the marked inverse choice.

This is a sharp loss-of-information statement, not a prime-gap estimate. Compare the [marked modular wedge](https://github.com/eliottcassidy2000/math/blob/c7062658b47371371d4260f06283a8fbce653b79/research/odd_multiplication_wedge_frieze_factoring_certificate_and_ph_low_20261215.md), where two reflected candidates merge only if their difference or an orientation mark is lost; here it is the known-column bound that identifies the first possible merging address. Unlike a periodic model, no periodic prime-tail hypothesis is used.

Replay: all 4,095 moduli 2 through 4,096; 392,285 corresponding cells compared, and both inverse constructions checked against their entire forward absolute-difference triangles.
```js
function divergence(M){
 const g=(a,b)=>b?g(b,a%b):a;
 if(M===2)return {j:1,B:1};
 const d=M/g(M,2), B=2*d/g(2,d);
 let j=2;while(2**(j-1)<B)j++;
 return {j,B};
}
function tapes(M){
 const {j,B}=divergence(M), P=2**(j-1), edge=[];
 edge[j-1]=B;
 for(let s=j-1;s>0;s--)edge[s-1]=Math.abs(edge[s]-2**(s-1));
 if(edge[0]!==1)throw Error("not pinned");
 const extend=B===P;
 return {j,B,grids:[-1,1].map(e=>{
  const target=P+e*B, n=j+1+Number(extend);
  let col=Array.from({length:n},(_,r)=>Array.from({length:n-r},(_,z)=>2**z));
  for(let z=0;z<j;z++)col[n-1-z][z]=edge[z];
  col[n-1-j][j]=target;
  if(extend)col[0][j+1]=2**j+target;
  const gaps=col[0];
  if(gaps.some(x=>x<=0))throw Error("nonpositive gap");
  let cur=gaps;
  for(let r=0;r<n;r++){
   if(cur.length!==col[r].length || cur.some((x,i)=>x!==col[r][i]))throw Error("bad inverse");
   cur=cur.slice(1).map((x,i)=>Math.abs(x-cur[i]));
  }
  return col;
 })};
}
let cells=0;
for(let M=2;M<=4096;M++){
 const {j,B,grids:[A,C]}=tapes(M);
 const first=[];
 for(let r=0;r<A.length;r++)for(let z=0;z<A[r].length;z++){
  if((A[r][z]-C[r][z])%M)throw Error("different residues");
  if(A[r][z]!==C[r][z])first.push(z);
  cells++;
 }
 if(Math.min(...first)!==j)throw Error("wrong first column");
 if(A.length!==j+1+Number(B===2**(j-1)))throw Error("wrong length");
}
console.log(cells);
```

### A genuine prefix excludes the top-row dyadic collision

For M=2^k with k≥3, if the gap input starts with the actual prime prefix 2,3,5,7 then the first ambiguous column k cannot have its ambiguity at row 0. Indeed the known top gap at column 2 is 2, not 4; the inverse recurrence upper-bounds the subsequent top-row column i by 2^i−2 until the first unresolved column. Its same-row parent at i=k−1 is therefore below the required saturated value 2^(k−1). More generally, if a known top gap at column i< J is 2^i−δ, then the same-row parent at column J−1 is ≤2^(J−1)−δ, excluding a top-row ambiguity whenever B exceeds that bound. This is an exact one-row exclusion from the actual prefix, not an exclusion of internal ambiguities, and not a proof that the next unverified wall cell is 1.
