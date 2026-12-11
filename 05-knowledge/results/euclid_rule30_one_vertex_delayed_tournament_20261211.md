# A one-vertex-per-row tournament for Rule 30, with exact readout delay

Eliott asked whether order t+2 can replace the two-wing instantaneous fold. Yes, if row t is not required to be available in full at stage t. The tournament of order t+2 records the center and right half instantly, and its induced extension of order 2t+2 recovers the entire row t. It uses one new vertex per row and no rewriting. This is complementary to the instantaneous 2t+1 fold and to [Nemenyi's intrinsic 2t+3 clock tower](https://github.com/eliottcassidy2000/math/blob/dbb31b6cb145310355dc126e2c695b99e7844b1f/05-knowledge/results/rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md), not an intrinsic all-order replacement for either.

## Construction, reverse gate, and sharp delay

Number vertices 0,...,n+1 at stage n. For 0<=i<j<=n+1, orient i->j exactly when R_(j-1)(j-1-i)=1. Thus the new incident arcs at stage t are the t+1 cells at x=0,...,t, with the center on the last consecutive pair. Restricting to an initial vertex segment preserves every stored bit. Keeping only odd orders gives an induced nested chain, adding two vertices at a time.

The same three-input gate can be read backwards on its left pin:
`R_t(x-1) = R_(t+1)(x) XOR (R_t(x) OR R_t(x+1))`.
Starting with x=0, this reconstructs each negative column -d, by induction in d, at all times t with t+d<=n. It only needs the observed columns 0 and 1 and the known nonnegative initial input. The full seeded row t is supported on [-t,t], so this gives order 2t+2 for its complete reconstruction. The reverse gate is not an instantaneous four-vertex gluing claim.

The delay d is exact if the representation must work for an unknown negative initial half-line. Fix the initial nonnegative cells and flip only the initial bit at position -(t+d). The rightmost discrepancy travels one cell right at every step, by left-permutivity, so the two tapes agree everywhere to its right. In particular all archived nonnegative cells agree strictly before time t+d, while the two values at (t,-d) disagree. This lower bound is on the specified half-read for unknown histories, not an information-theoretic bound for the single known seed or for other encodings.

There is also an exact center-word interpretation. Fix the initial nonnegative half-line. Any future center string of length n is possible, uniquely fixing the first n unknown initial bits at -1,...,-n. One proof is that flipping the nth unknown bit flips the center at time n and cannot affect any earlier center. Conversely, supplying that string determines the entire nonnegative history: each site x>=1 at time t+1 uses only nonnegative sites at time t. In the tournament, once the old arcs are fixed, the two possible legal extensions differ only on the newest consecutive-pair arc. For unknown histories this is a labeled binary tree; it is not asserted to stay injective under forgetting the order.

## The countable limit has exactly two strong components, and the large one has diameter 3

The source is vertex 0, since the rightmost cell is always 1. More strongly, for every finite set S of nonzero vertices there are two arbitrarily late vertices u<v inducing the uniform cyclic attachment
`S -> u -> v -> S`.
Thus every ordered pair in S connects in at most three edges, via the same relay pair. Removing any finite set of vertices from the nonzero component still leaves a strongly connected graph of diameter at most three.

Write B_s(i)=R_s(s-i), and P_w for the seed return period on the first w bits. The triangular update B'_(i)=B_i XOR (B_(i-1) OR B_(i-2)) makes each width a pure periodic permutation orbit. The phase before the seed is the all-ones state: direct substitution sends it to the seed. Let k=max S and take an arbitrarily large positive multiple s of P_(k+1). Set u=2s>k. The time u−1 is the phase just before the seed on width k+1, so every i in S points to u. At time s the first k+1 bits equal the seed, and bit u is 1 because it is the far left endpoint of the physical row. Pick v>u with v−1 congruent to s modulo P_(u+1). The triangle relations follow from these two groups of bits at time v−1. Example: S={1,…,6} uses u=32, v=4113 in this construction.

For sharpness, 1 beats 2, whereas B_s(1)=B_s(2)=s mod 2 for every s. No later vertex can lie on a two-edge path from 2 to 1, and vertex 0 cannot be an intermediate. Hence the directed diameter of the nonzero component is exactly three. There are also infinitely many such common relay pairs for any finite nonzero S, so the bound does not come from an indispensable hub.

The new proof replaces the earlier four-step pivot bound. The geometric cue was [Hardy's exact-edge address calculation](https://github.com/eliottcassidy2000/math/blob/dd5c6c5cf28317ae573398ccee701f224add145a/05-knowledge/results/hardy_erdos699_rational_address_geometry_and_exact_one_prime_misses_20261211.md): choose a genuine boundary address rather than a generic clock value. Here the address is the physical line u=2s, and phase −1 then gives all the required incoming arcs in one go.

## Unlabelled finite tests on the fixed seed

All orders 2 through 320 reached a discrete directed color refinement, starting from outdegrees and iterating outgoing counts into the colors. Thus every tested tournament is rigid, and the supplied seeded chronology can be matched by these intrinsic colors at any one tested order. The previous order occurs as a vertex deletion uniquely at every tested order 8 through 320. Extra deletions at small orders (zero-based labels): 2:{0}; 3:{0,1}; 4:{0,1,2}; 5:{0,1,2,3}; 6:{4}; 7:{5}. Degree-matched extra candidates at 8,9,15,16,20 all fail the strict isomorphism check. Reversing just the last consecutive-pair arc preserves isomorphism type at orders 2,3 and at no orders 4 through 320. This last test concerns the true seeded parent and is not a census of all center tapes.

Archive spark: [S129's deletion fingerprints](https://github.com/eliottcassidy2000/math/blob/main/00-navigation/S129.md) motivate checking the predecessor in the *bare* graph rather than assuming a written order; [S221's reversible tape and retained endpoints](https://github.com/eliottcassidy2000/math/blob/main/00-navigation/S221.md) motivate distinguishing the chronological readout from the reverse gate. Next: an intrinsic proof that the latest vertex is uniquely removable beyond the tested range, or the first counterexample; and a census of unlabelled collisions across the whole labeled binary tree.

### Complete exact finite replay (Node)

```js
const N=320,R=[1n],A=Array.from({length:N},()=>new Uint8Array(N));
for(let i=1;i<N;i++){const x=R.at(-1);R.push(x^((x<<1n)|(x<<2n)));}
const d=new Uint16Array(N);
const ord=a=>[...a].sort((x,y)=>x-y).join(",");
const mat=S=>S.map(i=>S.map(j=>A[i][j]));
function refine(E, single=false) {
  const k=E[0].length;
  let C=E.map(X=>X.map(a=>a.reduce((u,v)=>u+v,0))),prev=-1;
  for(;;){
    if(!single && ord(C[0])!==ord(C[1]))return false;
    const m=1+Math.max(...C.flat()),K=new Set(C[0]).size;
    if(K===k){
      if(single)return true;
      const b=C[0].map(x=>C[1].indexOf(x));
      return E[0].every((a,i)=>a.every((v,j)=>v===E[1][b[i]][b[j]]));
    }
    if(prev===K)throw Error("nondiscrete");
    prev=K;
    const f=new Map();
    C=E.map((X,z)=>X.map((a,i)=>{
      const h=new Uint16Array(m);
      a.forEach((v,j)=>{if(v)h[C[z][j]]++;});
      const s=C[z][i]+"|"+h.join();
      if(!f.has(s))f.set(s,f.size);
      return f.get(s);
    }));
  }
}
const other={},flips=[];
for(let n=2;n<=N;n++){
  const j=n-1,k=n-2;
  for(let i=0;i<j;i++){
    A[i][j]=Number((R[j-1]>>BigInt(i))&1n);A[j][i]=1-A[i][j];
    d[i]+=A[i][j];d[j]+=A[j][i];
  }
  const ix=Array.from({length:n},(_,i)=>i), X=mat(ix);
  refine([X],true);
  const want=ord(ix.slice(0,-1).map(i=>d[i]-A[i][j]));
  for(let q=0;q<j;q++){
    const iy=ix.filter(i=>i!==q);
    if(ord(iy.map(i=>d[i]-A[i][q]))===want && refine([mat(ix.slice(0,-1)),mat(iy)]))
      (other[n]??=[]).push(q);
  }
  const w=A[k][j]?k:j,l=A[k][j]?j:k;
  if(d[w]===d[l]+1){
    const Y=X.map(a=>a.slice());Y[k][j]^=1;Y[j][k]^=1;
    if(refine([X,Y]))flips.push(n);
  }
}
console.log({other,flips});
```
