# Sharp noisy adaptive pair-read density at two and three Pascal contacts

Start from [Hadamard's one-to-two change of order](https://github.com/eliottcassidy2000/math/commit/362e325a8ed225829e3b055090a60991e385c3a6) and the [raw-probe submask tiling](https://github.com/eliottcassidy2000/math/commit/d813088267dd7011ade25dd1084348092227c4ed). The exact leading coefficient is attainable by adaptive recovery with pair queries, even with any fixed s adversarial lies and e visible erasures.

Given n positions of a causal binary raw tape, write its contact stream as P(x) times the tape truncated at n, where P=(1+x)^r, r≥1 is fixed. There are at most b contacts for b=2 or 3. Take T to be the least power of two at least r and put h=wt((1+x)^(T−r)). The least worst-case adaptive read count, allowing raw and pair-XOR queries, is
```
(s+1)n/(2h) + O_(r,s,e)(log(n+2)).
```
Here the lower bound is (s+1)(n−T)/(2h), including for detection alone, and the upper is for full recovery. This is a binary promise model, not a sparse-prime-contact theorem.

## First recover what reaches the terminal window

Keep a register of recovered contacts, subtracting their known raw responses from subsequent queries by XOR. This preprocessing preserves the lie/erasure budget. Raw truths needed outside the main scan can be recovered by majority from 2s+1 non-erased reads. By querying the last T+r raw positions, recover all contacts in the last T positions (if n is small, query all). Subtract them. The remaining contacts all occur before the last T raw positions, where responses are now a full period. If that period is nonzero, select one of its nonzero phases. On this stride-T phase the raw bit starts from zero at negative time and finishes at one. Binary search maintaining unequal endpoints finds adjacent stride points with unequal bits. Monotonicity is not required. Their difference proves there is a contact between those points: every earlier contact gives the same raw bit at times T apart. Inspect the bounded local window, find a true contact, subtract it and iterate. At most b iterations use O_(r,s,e)(log(n+2)) queries.

When the terminal period is zero, extend the residual tape with zeros. Its contact image is then a polynomial, supported strictly before the terminal audit because the last r raw bits are zero. Since P has factor 1+x, the number of contacts is even. Under either budget this leaves zero or exactly two. The latter must be at a and a+uT: divisibility of 1+x^d by (1+x)^r is equivalent to T dividing d. The raw word is u copies spaced by T of the motif B=(1+x)^(T−r) shifted to a.

## One hit per block, then half-pair the rails

The support S of B is the submasks of T−r. Let C be the negatives modulo T of the submasks of r−1. The disjoint mask digits add without carries to all residues, so every translate a+S meets C modulo T in exactly one site. There are T/h retained phases. The surviving terminal-zero tape on these phased sites is either empty or one contiguous interval on exactly one phase rail, with one hit per T-block of the compact motif. Thus the total retained raw sites are n/h+O_r(1).

On a rail of length L, put m=floor(L/2). Pair j with j+m on the first 2m sites. Inspect any unpaired site and one representative of the paired part directly. No nonempty interval can evade: on the paired part a proper interval cannot be invariant under the additive half-turn of a cycle, and the full interval contains the representative. The phase count is fixed, so the resulting bank has n/(2h)+O_r(1) reads.

Try a query up to s+1 non-erased times. A positive reply is audited by majority reads of the endpoints. At most s false positive audits occur across the scan, and a truly distinguishing query cannot be hidden on all s+1 retries. Visible erasures are repeated at total additive cost O(e). Once one true positive arrives, read both endpoints if needed to locate a marked 1, then binary-search both edges of its single interval on that rail. The first marked 1 bounds the first contact to a window of T consecutive candidates (a+min motif support≤first mark≤a+max motif support), and the number of consecutive marks is u. Inspect the bounded raw window to read the actual first contact; the second is a+uT. This proves robust full recovery, not only detection.

On an honest zero transcript, for every admissible one-motif translation the algorithm must have asked at least s+1 queries with a different true answer on that translation. Otherwise s lies would keep this alternative on the zero branch. A read touches at most two raw sites, each in h translate supports, and there are n−T admissible pairs (a,a+T). This proves the leading constant is optimal.

For width nine, T=16 and h=8, so the optimal noiseless pair density is 1/16 for either budget, and the one-lie density is 1/8. This does not contradict the previous 1/8 *raw*-probe density. For four allowed contacts terminal silence can leave two compact intervals, and this pairing alone need not separate them.

## Replay of the two finite mechanisms

The following checks widths through 80, the unique phase per shift and its extraction from repeated motifs, and every nonempty interval up to rail length 34. The adaptive boundary recovery and noise guarantee are proved above.
```js

let motifs=0,marked=0,tests=0;
for(let r=1;r<=80;r++){
 let T=1;while(T<r)T*=2;
 const S=[],C=[];
 for(let j=0;j<T;j++){if((j&(T-r))===j)S.push(j);if((j&(r-1))===j)C.push((T-j)%T)}
 for(let j=0;j<T;j++){const a=S.map(x=>(x+j)%T).filter(x=>C.includes(x));if(a.length!==1)throw Error("tiling");motifs++}
 for(let L=1;L<=34;L++){
  const m=Math.floor(L/2);
  for(let a=0;a<L;a++)for(let b=a;b<L;b++){
   const hit=j=>a<=j&&j<=b;
   if(!hit(0)&&!(L%2&&hit(2*m))&&![...Array(m).keys()].some(j=>hit(j)!==hit(j+m)))throw Error("missed interval");
   tests++;
  }
 }
 for(let j=0;j<T;j++) for(let L=1;L<=5;L++){
  const pos=[];for(let i=0;i<L;i++)for(const u of S)if(C.includes((j+i*T+u)%T))pos.push(j+i*T+u);
  if(pos.length!==L || pos.some((v,i)=>v!==pos[0]+i*T)) throw Error("sparse extraction");
  marked++;
 }
}
console.log({motifs,marked,tests});
```
