# Reverse-engineering Collatz parity through arbitrary linear Rule 90 reads

Start from the [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/marked-read-frontiers.md) and the [integral evaluation obstruction](https://github.com/eliottcassidy2000/math/blob/d623f0100af33013a6e50a4e9b3f59b4fc6663b5/research/hadamard_absolute_shtuka_exact_evaluation_height_loss_20261214.md): the same observer can lose different information on different carriers, and a missing mark need not cost the same in the discrete and the completed setting. Here the carrier, observer, kernel and inversion cost can all be specified. This is a classical test case for the project's “absolute-shtuka” program, **not** a construction of an absolute shtuka.

Let T be the shortcut Collatz map, Q(x)=(T^i(x) mod 2)_(i≥0) its one-sided parity tape, and S left shift. Over F2 put D=1+S, the adjacent XOR update (Rule 90 on compressed addresses). Then D^(2^j)=1+S^(2^j) by characteristic-two Frobenius. The parity-coordinate bijection Z2 to the one-sided full shift is the [Bernstein–Lagarias conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf). One-step D and shift-induced quotients have been studied by [Monks–Yazinski](https://monks.scranton.edu/files/pubs/AutoConjV13.pdf) and [Kraft–Monks](https://monks.scranton.edu/files/pubs/KraftMonks.pdf); the classification below retains a whole family of linear reads and distinguishes the basin from its 2-adic completion.

## Exact simultaneous decoder on the positive basin

Take any nonzero finite family of observers P_i(S)Q(x), and write g=gcd(P_i)=S^a h(S), h(0)=1. Let B be the positive integer basin of the 1↔2 cycle (assumed for the inputs, **not** for all positive integers). Then two starts x,y in B give identical joint full readouts if and only if either
1. T^a(x)=T^a(y); or
2. h(1)=0 and {T^a(x),T^a(y)}={1,2}.

**Proof.** Equality of all observations is equivalent to g(S) applied to the tape difference being zero: divisibility gives one direction and polynomial Bézout gives the other. After removing S^a, the relevant difference u is the XOR of the parity tapes of the two iterates. Since both iterates converge, u is eventually a constant c. If c=1, the eventual constant block forces h(1)=0. In either allowed case the sequence u+c is finitely supported and annihilated by h(S). Because h(0)=1, the last nonzero position cannot vanish under that operator. Therefore u=c everywhere. For c=0, parity conjugacy identifies the iterates. For c=1 the two parity tapes are complementary. Once both are in the cycle, their pair is (1,2) or (2,1), and it has a unique complementary-parity positive predecessor pair, namely the reversed pair: the odd predecessor of m exists exactly for m≡2 mod 3, and equals (2m−1)/3. Step backward to recover the asserted pair. Conversely each listed case makes the g-read agree.

For every d≥1 the **entire** D^d readout determines a positive basin input except for {1,2}. A single known starting parity resolves that last pair. In particular no extra mark is needed for an odd positive input in the basin. This includes tournament Hamilton-path counts already known to reach the cycle, by Rédei's oddness theorem, but it recovers the **count**, not the original tournament, and proves neither Chan–Pak nor Collatz.

An exact finite decoder is available with a hitting deadline: for a=0, if both candidates have entered the cycle by step N, the first N bits of the g-read suffice when g(1)=0, since their remaining difference read is automatically zero. When g(1)=1 the first N+1 bits suffice, with the bit at N detecting different cycle phases. A known hitting deadline lets one integrate backward, trying the two cycle tails and rejecting any noninteger inverse or parity violation.

## Completion and finite truncation have different information costs

For a nonzero g of degree r, every full g(S)-read has exactly 2^r lifts in Z2: assign the first r tape bits arbitrarily and solve each next bit using the coefficient 1 of S^r. The first m output bits similarly have exactly 2^r preimage classes modulo 2^(m+r). Crucially **each class contains infinitely many positive starts in B**, not just formal 2-adic tapes.

To see this, prescribe the first n parity bits. The iterate on that cylinder is (3^s x+C)/2^n, where s is the number of ones. If s>0, the last odd move gives C≠0 mod 3. Powers 2^j run through all units modulo 3^s (2 is primitive modulo 3^s), so choose infinitely many j with 2^(n+j)≡C mod 3^s. The positive integer x=(2^(n+j)−C)/3^s for large j has the prescribed parity word: the congruence modulo 2^n of the numerator forces the unique parity cylinder. It lands at 2^j. If s=0 take x=2^(n+j) directly. Thus no fixed finite observation length decodes all of B, even with initial parity marked for the positive odd case (every nonempty cylinder it leaves still contains infinitely many basin starts). Globally r initial tape bits suffice to choose a full 2-adic lift and r bits of arbitrary binary side information are necessary in the worst case.

There is also a topological obstruction: for a positive-degree polynomial with g(0)=1, the inverse on the singleton part of its basin image is discontinuous at every singleton read. At any such input choose another 2-adic lift; approximate that lift by basin starts in successively longer parity cylinders. Their readouts approach the original read but the starts stay in a different cylinder from the original start. Apart from finitely many exceptional points, all approximants can be chosen in the singleton part. Full injectivity on the discrete carrier therefore does not amount to a continuous or uniform finite inverse in its natural 2-adic topology.

## A marked 27 / 127 check

Under this convention 27 and 127 first hit {1,2} at steps 69 and 30. Their first unequal observed positions (zero-based) at depths 0,1,2,4,8,27,127 are respectively 2,1,0,2,0,1,1. Depth need not hide information monotonically at a fixed observed address, despite exact global recovery on their basin.

```js
const T=n=>n%2n?(3n*n+1n)/2n:n/2n;
function tape(n){
 let hit, a=[];
 for(let i=0;i<400;i++){
  if(hit===undefined&&(n===1n||n===2n))hit=i;
  a.push(Number(n%2n));n=T(n);
 }
 return [hit,a];
}
const [h,x]=tape(27n), [k,y]=tape(127n);
let t=x.map((b,i)=>b^y[i]);const at=[];
for(let d=0;d<=127;d++){
 if([0,1,2,4,8,27,127].includes(d))at.push(t.indexOf(1));
 t=t.slice(1).map((b,i)=>b^t[i]);
}
if(h!==69||k!==30||at.join()!=="2,1,0,2,0,1,1")throw Error("fixture");
```

**General reusable distinction.** The observer ideal (g), its delayed factor S^a, its action on terminal phase h(1), and the carrier B versus Z2 are separate marks. Forget any one of those and statements about injectivity, decoding price, or continuity change. This does not transport to prime-gap magnitudes in Gilbreath merely because the binary stencil is the same.
