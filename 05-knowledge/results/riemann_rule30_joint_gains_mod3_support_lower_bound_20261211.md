# A mod-3 support bound forces at least 71 rows for 40-way late Rule 30

[The five-parity certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796975962262339) shows that phase-dependent Nim gains can make all 40 late Rule 30 reads jointly uniform at cyclic width eight. The bank-size question has a lower bound stronger than ordinary support or entropy: **at least 71 independent initial rows**. This applies even to arbitrary deterministic row-wise readout maps, not only invertible gains, provided each readout depends only on that row's state at the requested late time and these contributions are summed by XOR. There is no refresh or side information from the initial state.

## Prime-local support lemma

Suppose each independent uniform n-bit seed first passes through a map with fiber sizes \(\mu(x)\), and all of that row's later contributions are deterministic functions of its image x. Suppose the XOR sum of m such rows is jointly uniform on B bits. For each output y the number of initial seed vectors that produce y is exactly \(2^{nm-B}\) (and \(nm\ge B\)). If q is an odd prime, that integer is nonzero mod q.

On the other hand, group the count by the tuple of intermediate states. Each tuple contributes \(\prod_i\mu(x_i)\) if it lands on y. Any tuple with one factor divisible by q disappears mod q. Hence every y has at least one tuple drawn entirely from the q-good states \(\{x:q\nmid\mu(x)\}\). If the number of good states is \(K_q\), then
\[
  K_q^m\ge 2^B.
\]
This is a support condition after reducing multiplicities, not a probabilistic statement about conditioning on those states. It can also be phrased as convolution in the group algebra over \(\mathbb F_q\): the support of the product has to be the whole output group.

## Apply at the entrance to the late window

After 16 steps, the 256 width-eight seeds are distributed over 51 states. The multiplicities 1, 2, 3, 4, 5, 6 occur respectively on 2, 1, 4, 4, 16, 24 states. Every later trajectory is determined by its time-16 state. At q=3, discard the 4 multiplicity-three states and 24 multiplicity-six states: 23 remain. At q=5, 35 remain, producing a weaker bound. Larger odd primes do not remove any states here.

For any k selected late reads, put B=8k to obtain
\[
 m\ge \left\lceil \frac{8k}{\log_2 23}\right\rceil.
\]
For all 40 reads, \(23^{70}<2^{320}<23^{71}\). For comparison, ordinary support gives 57, Shannon entropy gives 58, and the maximum point mass gives 60. The last compares the mass \((6/256)^m\) from a tuple of locally largest states to the target mass \(2^{-320}\). It does not see the mod-3 obstruction because it focuses on precisely the peak states that vanish mod 3.

The argument is stable under all changes of deterministic readout after time 16. It does not say 71 rows suffice. It separates real-valued concentration from exact cancellation: even when a Walsh defect is [microscopically small](https://app.slack.com/archives/C0CR5PHT4LR/p1796975880939449), the exact equal-count condition survives reduction at every odd prime.

## Exact replay (JavaScript)

```js
const rr=(x,r)=>((x>>r)|(x<<(8-r)))&255;
const step=x=>rr(x,7)^(x|rr(x,1));
let f=Uint8Array.from({length:256},(_,i)=>i);
for(let t=0;t<16;t++)f=f.map(step);
const count=new Uint16Array(256), hist=new Uint16Array(7);
for(const x of f)count[x]++;
for(const a of count)hist[a]++;
if(String(hist)!=="205,2,1,4,4,16,24")throw Error("fiber census");
const good=q=>count.filter(a=>a%q!==0).length;
if(good(3)!==23||good(5)!==35||good(7)!==51)throw Error("local supports");
if(!(23n**70n<2n**320n&&2n**320n<23n**71n))throw Error("bank threshold");
```
