# Fixed marked hub: exact inverse grammar and absolute coverage census

**PROVED grammar, FINITE-EXACT census.** This is a restricted Hamilton-count family, not all tournaments. It uses the same marked receiver distinction as the [November transitive run compiler](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/session282_chanpak_20261112/targeting/PROOF.md), including a real empty-seam debit that cannot be removed just by comparing asymptotic modes.

## Physical recurrence

Given a tournament I with named hub u, let H be its Hamilton path count, D=H(I−u), and C=∑_{u∈S⊆I} H_start(u)(I[S]) H(I[I−S]), including empty complement path. Add transitive tapes X (length t≥1) and O (length n≥1). Direct I→X→O, I−u→O, and u→O except for incoming u edges indexed by W⊆{0,...,n−1} in transitive O order. Interpret W as its binary integer, define rev_n(W) by reversing n binary bits, and
```
Q(W)=Σ_{i<j both in W} 2^(j−i−1) + #{adjacent pairs in W}.
B=2^t C.
H'=H+B W−D Q(W), C'=B 2^n−D rev_n(W), D'=D.
```

Proof for H': paths not returning to u are exactly the ordinary I path followed by the full X and O tapes (all cross-arcs forward except that X stitches the exit). A path using a return must have pattern I₁ X₁ O₁, u I₂ X₂ O₂, where O₁ is nonempty ending in W. Its I split count is C, its X assignment is 2^t, and its O split count is W: if the maximum of O₁ is index j∈W, each of the j preceding O sites freely chooses its chunk. The sole forbidden empty seam is I₂ empty after u, X₂ empty, with O₂ starting at i∈W. This costs D, with both O₁ maximum and O₂ minimum in W. If i<j, the middle j−i−1 sites choose either chunk; if j<i, the only possible case is i=j+1 with one choice. This gives Q. For C', neither ordered path may return from O to I (the first starts at u and the other omits u). Split I in C ways and X,O freely, except when the I chunk of the first path is just u, its X chunk is empty, and its O chunk begins in W. Fixing the minimum j gives 2^(n−1−j) choices, so the debit is D rev_n(W). D' is unchanged because after deleting u all three tapes form an ordinal join. This proves every identity using actual paths.

Take root I={u}, so (H,C,D)=(1,1,1), and D remains 1. All nonempty-mask stages maintain strongness once the first stage occurs, because every old vertex is reachable from u, I→X→O, and a nonempty W supplies O→u; old vertices also reach u through the newly attached tapes.

## Canonical masks, growth and complete finite bounds

Q(2v)=Q(v), Q(2v+1)=Q(v)+v+(v mod2), directly from pairs involving the new least significant bit. In particular 0≤Q(W)≤W−1 for W≥1 by induction; Q is even.

Empty stages multiply C by a power of two and do not change H. Likewise padding with leading zeros multiplies C' by a power of two and does not change H'. Any such multiplier can be absorbed in the next t, so for H coverage eliminate empty stages and strip leading zeros. Trailing zero bits in W can be stripped by moving their number from n to t: Q and rev_n unchanged and both BW and B2^n unchanged. Hence assume W odd and n its exact bit length, t≥1. Then every C is odd, including the root.

For all n-bit W (including padded zeros), define R_n(W)=Q(W)+2^n−W−rev_n(W). For W=2v, R_n=R_(n−1)(v)+2^(n−1)−v, so R_n≥1 once the previous value is nonnegative. For W=2v+1, R_n=R_(n−1)(v)+(v mod2)−1. If v is even, the previous even case supplies the needed unit (base R₀(0)=1). Thus R_n≥0 universally. It follows that
```
C'−H'=(B−1)(2^n−W)+R_n(W)−H ≥ B−1−H.
```
Starting H=C=1, induction gives C≥H at every canonical stage. Furthermore H'−H=BW−Q(W)≥(B−1)W+1≥B≥2C≥2H. Hence H'≥3H: a nonempty stage triples the absolute count, with no cancellation escaping the height bound. Also C'≤B 2^n≤2BW≤4(H'−H)≤4(H'−1). Consequently a terminal count H>1 has only the finitely many odd marked candidates H≤C≤4(H−1).

## Exact backward decoder: binary cut rather than unbounded mask search

Given a candidate odd C'>1, every canonical predecessor is obtained from a positive mask width n with 2^n<C'+1 and
```
B=ceil(C'/2^n) even,
U=B2^n−C' (odd, 2^(n−1)≤U<2^n),
W=rev_n(U),  t=v₂(B), C=B/2^t.
H=H'−BW+Q(W).
```
These conditions ensure a canonical nonempty block. For n≥2 they are precisely a 10 seam at bit positions n,n−1 of the binary expansion of C' (the next upper bit is 1 and the highest low bit is 0). n=1 instead requires C'≡3 mod4. The quotient ceiling may be computed exactly from shifts. Accept only H≥1, H odd, C≥H and H'≥3H, and recursively reduce to (1,1). The inverse relation is iff by the forward proof and canonical normalization. The recursion terminates with logarithmic depth in H'. This is a complete finite absolute-target decoder, not a polynomial-time claim about worst-case branching.

Interestingly *the marked value alone has no missing odd targets*: every odd C'>1 is obtained from root C=1 by a single block. If C' is all binary ones, choose n=1; otherwise take n to be the length of its suffix starting at the first zero after the leading ones. Then B is a power of two ≥2 and U meets the indicated mask bounds. The inverse gives the canonical root block. This does not make H arbitrary: the companion H is determined by that block, and losing it is the scalar-projection error.

## Exact forward reachability through one million

Forward DP gives a separate exhaustive evaluator. Only states below the cap need be retained. Given H,C, use B=2C,4C,... with B−1≤N−H and odd W≤(N−H)/(B−1); all remaining choices exceed the cap since Q(W)≤W−1. Record H'≤N. If H'+2C'>N, no descendant fits the cap, so discard the state after recording its count. Canonicalization proves these bounds exhaust all grammar words, including ones with arbitrarily many initial empty or zero-padded steps.

At N=1,000,000, **249,077 of 500,000 odd integers** are attained by this restricted grammar, approximately half. Among the first ignored values are 7,13,21,29,35,41,43,49,55,57,59,67,71,75,77,83,89,93,101. This explicitly shows the grammar misses many admissible Chan–Pak targets (for example 13), so it cannot by itself prove all-odd coverage. It does not prove any new universal Hamilton-count exclusion, nor a limiting density of the grammar. Prefix counts: 278/500 (≤999), 2595/5000 (≤9999), 10142/20000 (≤39999), 25116/50000 (≤99999). Independent literal subset Hamilton and marked two-cover DP matched the recurrence on 240 small physical extensions of four cores.

```js
const N=1000000,Q=new Int32Array(N+1),L=new Uint8Array(N+1),R=new Int32Array(N+1);
for(let W=1;W<=N;W++){let u=W>>1,j=31-Math.clz32(W);Q[W]=Q[u]+((W&1)?u+(u&1):0);L[W]=j+1;R[W]=R[u]|((W&1)<<j)}
let states=new Array(N+1),reached=new Uint8Array(N+1);states[1]=new Set([1]);reached[1]=1;
for(let H=1;H<=N;H+=2){let M=states[H];if(!M)continue;for(let C of M)for(let B=2*C;B-1<=N-H;B*=2){let lim=Math.floor((N-H)/(B-1));for(let W=1;W<=lim;W+=2){
 let K=H+B*W-Q[W];if(K>N)continue;let cn=B*2**L[W]-R[W];reached[K]=1;if(K+2*cn<=N)(states[K]??=new Set).add(cn);
}}}
let ct=0;for(let H=1;H<=N;H+=2){ct+=reached[H];if([999,9999,39999,99999,999999].includes(H))console.log(H,ct)}
```

## Archive bridges

[Fixed-prime-stock finiteness](https://github.com/eliottcassidy2000/math/commit/01ac85c0e6ea168cbe97ecb244cad70ee3e67a3d) restricts a fixed exponential-polynomial template, whereas here the marked C changes each stage through an explicit borrow. The [March/November run dictionary](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/session282_chanpak_20261112/targeting/PROOF.md) distinguishes the full two-cover from the rooted transfer; the empty seam is exactly what forces a second register. [Chan–Pak excluded 7 and 21](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) provides genuine universal controls, whereas the omissions of the present grammar only call for new operations.
