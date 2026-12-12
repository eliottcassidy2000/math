# Exact weighted word-deck dictionary for the indexed-invisible tournament cube

[Hadamard's Thue–Morse pairs](https://github.com/eliottcassidy2000/math/commit/758037f0c416b7a3bf3626f5a5849d937eabf808) show an unbounded induced-deck blind depth inside the fully indexed-invisible cube. The precise dictionary is a **weighted binary subsequence deck**: a wildcard selected slot costs one vertex, and a selected slot required to be B costs four. Equality of these counts through weight R is equivalent to equality of every ordinary induced tournament deck through R. This immediately imports the [Dudík–Schulman binary word-deck lower bound](https://users.cms.caltech.edu/~schulman/Papers/reconstruction_subsequences.pdf): the blind depth can reach exp(Omega(sqrt(log N))) at tournament order N, rather than only the logarithmic Thue–Morse construction. This is confined to the cube; it is not a bound for arbitrary tournament reconstruction.

## Equality in both directions

In the free algebra whose letters are strong tournament classes weighted by size, let D(A),D(B) be the subset-deck series of the two seeds. Ordered composition is multiplication in this algebra. Introduce two formal noncommuting variables X and Y of weights one and four. For word b in {0,1}^k use the universal series

    W_b(X,Y) = product_(i in order) (1+X+b_i Y).

A coefficient counts ordered subsequences of slots: X means either type and Y requires type B. Substitution X=D(A)−1, Y=D(B)−D(A) maps W_b to the actual core deck series with no loss of weighted leading information. Indeed, the degree-one part of X is 5x for the singleton x. In degree four, Y is, up to sign, Q+x^4−xc−cx with Q the strong four and c the cyclic triple. Project out every letter except x,Q. The leading substitution now sends X to 5x and Y to plus or minus (Q+x^4), which is injective on the free algebra over the rationals: rescaling the singleton and shifting Q by a pure x word is an invertible triangular generator change. Consequently any lowest-weight, nonzero part of a difference W_b−W_(b') stays nonzero in its own weight. This proves exact equivalence on core decks. Wrapping by the two singleton vertices doesn't affect the first differing order, since cards using either singleton are deterministic functions of strictly smaller core cards and which singleton vertices were used.

A common bit-string r-deck gives equality of all coefficients of W of ordinary length at most r, by summing over wildcard choices and deriving shorter decks by averaging. If any longer term differs, it must contain a Y, because coefficients of pure X depend only on k. Its weight is at least r+4. Thus binary word twins through r supply strong tournament twins through r+3, including all indexed masks and score data by the cube construction. Conversely decks through 4r give every W coefficient of length at most r. Counts for a pattern requiring some A slots can then be recovered by inclusion-exclusion, replacing the symbol meaning “either” by “either minus B.” Thus they recover the ordinary binary r-deck. This places exact worst-case deck depth in this class between the binary-word benchmark (plus harmless constants) and four times that benchmark. Common padding preserves the first difference by multiplication with a series with constant term one.

## Three shorter explicit examples

| Binary r | Slots | Word 1 | Word 2 | First different tournament order |
|---:|---:|---|---|---:|
| 3 | 7 | 0110001 | 1000110 | 7 |
| 4 | 12 | 011000100110 | 100010110001 | 8 |
| 5 | 16 | 0110000011100001 | 1000011100000110 | 9 |

They use 37, 62, 82 vertices instead of 42, 82, 162 from the corresponding Thue–Morse pairs. In each row the exact difference already appears in the coefficient of X^r Y, respectively 6, −30, 120 in the universal series. The first differing *tournament* order follows even if other typed words contribute, by the injectivity proof above. The replay finds these collisions by exact binary deck tabulation and checks their first weighted differences directly, without enumerating tournament decks of the larger wrapped graphs.

```js
function counts(word,k){
 const a=Array(1<<(k+1)).fill(0);a[1]=1;
 for(const c of word)for(let i=(1<<k)-1;i>=1;i--)a[2*i+Number(c)]+=a[i];
 return a.slice(1<<k).join(",");
}
for(const k of [3,4,5]){
 let hit=null;
 for(let n=k+1;n<=16&&!hit;n++){
  const H=new Map();
  for(let j=0;j<1<<n;j++){
    const w=j.toString(2).padStart(n,"0"),K=counts(w,k);
    if(H.has(K)){hit=[k,n,H.get(K),w];break;}
    H.set(K,w);
  }
 }
 console.log(hit);
}

function weight(w){return [...w].reduce((v,c)=>v+(c==="y"?4:1),0);}
function series(w,N){
 let a=new Map([["",1n]]);
 for(const bit of w){
  const b=new Map(a);
  for(const [u,v] of a)for(const c of bit==="1"?"xy":"x")if(weight(u)+weight(c)<=N)b.set(u+c,(b.get(u+c)??0n)+v);
  a=b;
 }
 return a;
}
for(const [a,b] of [["0110001","1000110"],["011000100110","100010110001"],["0110000011100001","1000011100000110"]]){
 const A=series(a,12),B=series(b,12),U=new Set([...A.keys(),...B.keys()]);
 const diff=[...U].filter(w=>(A.get(w)??0n)!==(B.get(w)??0n)).sort((a,b)=>weight(a)-weight(b)||a.localeCompare(b));
 const n=weight(diff[0]);
 console.log(a.length,n,diff[0],String((A.get(diff[0])??0n)-(B.get(diff[0])??0n)));
}

```
