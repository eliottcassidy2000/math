# Sharp ordered cross-pattern bounds from Rule 30's period-doubling coordinates

**Proved.** In the two-wing Rule 30 tournament, for each k≥1 one can select k left vertices on which every right-hand arc pattern occurs in exactly one time residue modulo 2^k. With those left vertices fixed, every k-by-d binary cross matrix occurs with increasing right vertices. There is an exact count and a sharp right boundary, and the maximum left radius of the selected bank is the smallest possible in the right-later model. Nothing here constructs an infinite self-embedding with both wings mobile.

## Optimal banks read the dyadic phase one bit at a time

Let B_t(a) be the inward-right packed register, with B_0 the single bit in slot 0 and
    B_(t+1)(a)=B_t(a) XOR (B_t(a−1) OR B_t(a−2)).
For left −a and right +b with b≥a, the physical cross arc carries B_b(a) by the square fold. The finite prefix of slots 0,…,a is permuted, since the update is triangular with coefficient one on the existing last bit. Its seed period T_a is a power of two, and adjoining one slot can only keep or double T_a. Indeed, the new bit accumulates an XOR of a driver of period T_(a−1), so after one old cycle its change is the same for every starting phase of that cycle. The periods cannot stay bounded, since the full seed register at ordinary positive time t has highest bit 2t and never returns to the seed. This is the [archived right-edge odometer](../../01-canon/theorems/THM-3458-rule30-right-edge-2-adic-odometer-and-moving-observer-boundary.md), used here as a physical pattern decoder.

Let A_j be the first radius a with T_a=2^j. Then A_j is exactly the first nonzero slot of B_(2^(j−1)) XOR B_0, i.e. the packed valuation v_(j−1) in [the dyadic section archive](../../01-canon/theorems/THM-3500-rule30-dyadic-section-cut-defect-and-cross-depth-valuation-carrier.md). At this first doubling the driver's accumulated change is one. Therefore
    B_t(A_j)=B_(t mod 2^(j−1))(A_j) XOR digit_(j−1)(t).
The lower j−1 time bits determine the first term, and its current reading determines the next time bit. This gives a compatible triangular bijection between residues modulo 2^k and the bits on A_1,…,A_k. In particular those k bits are independent fair bits over one full period, despite temporal dependence along each fixed slot. Reading fewer than k binary arcs cannot recover all 2^k phases. Reading from a left bank confined below A_k and putting the right vertex beyond all its anchors cannot give 2^k patterns either: the entire earlier register has period at most 2^(k−1). Thus the selected vertices are optimal both in number of bits and in largest left radius.

## Every ordered cross matrix, and its exact completion count

Fix the k left vertices at these radii. Let P=2^k and write the desired cross matrix in d successive columns, each a word of k bits. Decode each column to its unique time residue r_i mod P. Require all right positions b≥A_k, so the physical arc always uses the right register. Let g_1<⋯<g_d be the greedy placements: take the first number at least A_k in residue r_1, then the first number strictly after the previous one in each indicated residue. Every possible right placement is uniquely
    b_i=g_i+P n_i,     0≤n_1≤⋯≤n_d.
In fact the successive greedy gaps lie in [1,P]; subtracting an additional P would fail strict order. Consequently when the right radius is bounded by N the exact number is zero for N<g_d and otherwise
    binomial(floor((N−g_d)/P)+d,d).
This generalizes [Euclid's residue count with the contiguous left wing fixed](https://app.slack.com/archives/C0CR5PHT4LR/p1796966846221999?thread_ts=1796962312.723429): here there is no compatibility test or transient suffix loss. Every binary matrix is legal, with each wing individually transitive in its inherited order.

The sharp simultaneous cap for all d-column patterns is N=A_k+d·2^k−1. The upper bound follows greedily. For the lower bound, repeat d times the pattern in the last residue of the first complete period. Its d-th occurrence is exactly at the cap. In fact any set of k fixed left probes, with all right positions constrained to start at or after their maximum and the same starting radius imposed, needs at least d·2^k allowed slots to handle every matrix: each of the 2^k constant-column words must be available at least d times. The period-doubling bank attains both sharp bounds. For a fixed k, arbitrary infinite sequences of right columns can also be realized by the same greedy placement, but this does not transfer to the simultaneous countable-left problem.

Replay: first twelve pivots 1,3,4,6,7,9,15,16,24,25,27,29; all 8,190 finite phases through depth twelve and 5,050 exact ordered cross-matrix counts through four pivots and three right vertices.

<details><summary>Node.js exact replay</summary>

```js
const assert=require("node:assert/strict");
const mask=(1n<<128n)-1n, R=[1n], val=x=>{let n=0;while(x>0n&&(x&1n)===0n){x>>=1n;n++;}return n;};
for(let i=1;i<=4096;i++){const x=R[i-1];R.push((x^((x<<1n)|(x<<2n)))&mask);}
const piv=Array.from({length:12},(_,j)=>val(R[1<<j]^1n));
const encode=(t,k)=>piv.slice(0,k).reduce((s,a,j)=>s+(Number((R[t]>>BigInt(a))&1n)<<j),0);
const C=(n,d)=>{let c=1;for(let i=1;i<=d;i++)c=c*(n+1-i)/i;return c;};
let phases=0,patterns=0;
for(let k=1;k<=12;k++){
 const P=1<<k, a=piv[k-1], inv=[];
 for(let t=0;t<P;t++){const code=encode(t,k);assert.equal(inv[code],undefined);inv[code]=t;phases++;}
 assert.equal(R[P]&((1n<<BigInt(a+1))-1n),1n);
 for(let j=0;j<k;j++)for(let t=0;t<1<<j;t++)assert.equal((encode(t,k)^encode(t+(1<<j),k))&(1<<j),1<<j);
 if(k>4)continue;
 const N=a+3*P+2;
 for(let d=1;d<=3;d++){
  const actual=new Uint32Array(P**d);
  function rec(b,h,w){if(h===d){actual[w]++;return;}for(let x=b;x<=N;x++)rec(x+1,h+1,w*P+encode(x,k));}
  rec(a,0,0);
  let worst=0;
  for(let code=0;code<P**d;code++){
   let w=code,cols=[];for(let j=0;j<d;j++){cols.unshift(w%P);w=Math.floor(w/P);}
   let b=a-1;
   for(const col of cols)b+=1+(inv[col]-(b+1)%P+P)%P;
   assert.equal(actual[code],N<b?0:C(Math.floor((N-b)/P)+d,d));worst=Math.max(worst,b);patterns++;
  }
  assert.equal(worst,a+d*P-1);
 }
}
console.log({piv,phases,patterns});
```
</details>
