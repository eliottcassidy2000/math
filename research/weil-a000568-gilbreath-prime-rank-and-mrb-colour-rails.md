# The tournament bit that reads Gilbreath parity, and two MRB colour rails

Let \(a(n)\) be [A000568](https://oeis.org/A000568), the number of unlabelled tournaments. For \(m\ge2\) let \(B(m)\) be bit \(m\) of \(a(2m)\), counting the units bit as zero. This is a diagonal read of the binary table of tournament counts, not the raw parity of \(a(2m)\). There are two inequivalent ways to traverse it: by **integer address** \(m\), or by **prime rank** \(m=q_j\). The former gives a thin arithmetic support with a finite-state obstruction. The latter gives the exact input needed by the parity layer of Gilbreath and a deterministic mark for the MRB linear probe bank.

## 1. The Burnside bit and the order of the reads

A relabeling fixing a tournament has odd order: any nontrivial involution reverses the arc on an exchanged pair. For a permutation with odd cycle lengths \(\ell_1,\ldots,\ell_c\), pair orbits within cycles contribute \(\sum_i(\ell_i-1)/2\); between two cycles they contribute \(\gcd(\ell_i,\ell_j)\). Since the permutation has odd order, no pair orbit returns with its two endpoints exchanged. Each orbit therefore supplies one independent orientation bit. In Burnside's sum the denominator for this partition is \(\prod_i\ell_i\) times the product of the multiplicity factorials.

At \(n=2m\), \(c\) is even. After dividing by \(2^m\) the 2-adic valuation of a partition term is
\[
 \frac{c(c-2)}2+\sum_{i<j}(\gcd(\ell_i,\ell_j)-1)
                  -\sum_{\ell}v_2(t_\ell!),
\]
with \(t_\ell\) the multiplicity. For \(c\ge4\), the factorial cost is at most \(v_2(c!)\le c-1\) (the quotient is multinomial), so these terms are even. For \(c=2\), survival mod 2 requires coprime lengths; an equal odd pair of length at least three still costs at least one net valuation. Thus each unordered odd coprime split of \(2m\) contributes one in the leading position, and
\[
 2^m\mid a(2m),\qquad
 B(m)=\frac{\varphi(2m)}2\bmod 2
 ={\bf1}\{m=2\ \text{or}\ m=p^e,\ p\equiv3\pmod4,\ e\ge1\}.
\]
The last step is the product formula for \(\varphi\). This is the full-count first-bit case of [Euclid's sector arrival law](https://github.com/eliottcassidy2000/math/blob/d7da35c98e42388ed07b1ef885d3fc1f9d61dd19/research/euclid-a000568-every-even-cycle-sector-first-two-bits.md). His separate \(c\)-cycle sector reads the same bit at tournament orders \(2q_j+c-2\), at its own arrival position \(\delta_c\) after the normalization. Those are **sector** bits; lower sectors and binary carries need not leave them individually visible in the higher bits of the full count.

Taking only odd prime addresses removes all composite prime powers from the support description. If \(q_j\) are the consecutive odd primes and \(g_j=(q_{j+1}-q_j)/2\), their colour \(c_j=(q_j-1)/2\bmod2\) is exactly \(B(q_j)\). Let \(D\) be absolute adjacent difference, and \(\Delta=I+E\) with \(E\) forward shift over \(\mathbb F_2\). Then, without any assumption on prime gaps,
\[
 (D^d g)_j\bmod2=\Delta^{d+1}c_j
 =\bigoplus_{\substack{0\le h\le d+1\\h\text{ is a binary submask of }d+1}}
                         B(q_{j+h}).
\]
The first equality uses \(|x-y|\equiv x+y\bmod 2\) and the definition of \(g\), the second uses Lucas. At \(d=2^s-1\) this needs just the two diagonal bits at prime ranks \(j\) and \(j+2^s\); at \(d+1=2^s+2^t\) it uses the four corners. This gives the entire parity triangle of the **interior half-gap row**, not the ordinary integer triangle starting at 2. In particular the [prior Shiu/Pascal complexity obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/688d9b2678c79fd9ffe08756a0ec083fac41bc56/abstract-concepts/prime-half-gap-prefixes-unbounded-shifted-pascal-complexity.md) applies to the prime-ranked diagonal tape itself and every fixed difference of it. This is not a claim of finite-state simplicity after passing to consecutive-prime rank.

## 2. The integer-address diagonal itself is not automatic

The classical [prime number theorem in arithmetic progressions](https://people.math.harvard.edu/~elkies/M229.26/index.html) gives
\[
 \#\{m\le X:B(m)=1\}\sim \frac{X}{2\log X};
\]
higher prime powers contribute only \(O(\sqrt X\log X)\). This alone forbids a finite-state machine reading the binary address \(m\) and outputting \(B(m)\). Indeed, for a putative automaton accepting its 1-addresses on canonical words, call a state productive if some continuation accepts. If some reachable state has all its descendants productive, every length-\(L\) continuation from that state admits an accepted extension of bounded additional length. The accepted count up to that length is then \(\Omega(2^L)\), contradicting the displayed asymptotic. Otherwise each productive state has a bounded-length escape to a nonproductive state. Pad escape witnesses to a common block length \(J\). Every productive state loses at least one of its \(2^J\) successors in each block, giving accepted count \(O(2^{(1-\epsilon)L})\) for a fixed \(\epsilon>0\), also a contradiction to order \(2^L/L\). In particular there is no finite-state synchronized lookup of all bits of \(a(n)\) from the binary pair \((n,\text{bit index})\): the address line \((n,\text{bit index})=(2m,m)\) itself is a fixed-delay binary transduction.

## 3. A consecutive-prime witness for what the bit cannot recover

The following two 9-prime blocks have the same **ordered residues mod 24**, the same span 68, and the same first six leading half-gap entries after successive folds (including the initial half-gap). Their terminal integer values still disagree:
\[
\begin{array}{c|c|c}
\text{first prime} &\text{half-gap tape}& \text{left entries, depths 0 through 7}\\
90371 &(1,3,9,2,1,2,15,1)&(1,2,4,3,2,1,4,4)\\
363371&(1,3,9,2,1,14,3,1)&(1,2,4,3,2,1,2,0)
\end{array}
\]
The shared tournament colour tape is \(101001101\). Indeed both half-gap inputs agree coordinatewise modulo 12 and all corresponding absolute-difference entries agree modulo 2. The full parity read cannot distinguish a terminal 4 from 0. These are interior finite windows, not a counterexample at prime 2. Exact trial-division replay:

```js
const starts=[90371,363371], want=[[1,2,4,3,2,1,4,4],[1,2,4,3,2,1,2,0]];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const res=[];
for(let k=0;k<2;k++){
 const p=Array.from({length:69},(_,i)=>starts[k]+i).filter(prime);
 if(p.length!==9||p[8]-p[0]!==68)throw Error("not the claimed consecutive block");
 res.push(p.map(x=>x%24).join(","));
 let g=p.slice(1).map((x,j)=>(x-p[j])/2),a=[];
 while(g.length){a.push(g[0]);g=g.slice(1).map((x,j)=>Math.abs(x-g[j]));}
 if(a.join()!==want[k].join())throw Error("wrong fold");
 if(p.map(x=>(x-1)/2%2).join("")!=="101001101")throw Error("wrong colour");
}
if(res[0]!==res[1])throw Error("different residue tapes");
```


## 4. The two MRB rails from the same bit

In the [linear MRB Legendre prime-sign bank](https://github.com/eliottcassidy2000/math/blob/05af8633871e8ab9b231d9f630932f92e8613961/research/euler-mrb-prime-clock-hilbert-orthogonal-legs.md), take independent fair signs \(\epsilon_p\) and write, for each fixed positive integer \(k\),
\[
 X_k=\frac{\sum_{p>P}\epsilon_p p^{-k}}{\sqrt{\sum_{p>P}p^{-2k}}},\qquad
 Y_k=\frac{\sum_{p>P}(-1)^{B(p)}\epsilon_p p^{-k}}{\sqrt{\sum_{p>P}p^{-2k}}}.
\]
These are two reads of the **same** random signs, not separate banks. The \(Y\)-rail inserts exactly the diagonal tournament mark whose adjacent XOR gives Gilbreath half-gap parity. For every fixed number of probes the joint limit of \((X,Y)\) is Gaussian with two independent blocks, each with Gram matrix
\[
 G_{k\ell}=\frac{\sqrt{(2k-1)(2\ell-1)}}{k+\ell-1}.
\]
Indeed, for \(s>1\), partial summation of the prime number theorem gives \(\sum_{p>P}p^{-s}\sim P^{1-s}/((s-1)\log P)\). The two residue classes modulo four have that same asymptotic with a factor \(1/2\), so the cross term \(\sum_{p>P}(-1)^{B(p)}p^{-k-\ell}\) is little-oh of the unmarked sum. Each single-prime normalized weight is \(O_k(\sqrt{\log P/P})\). The centered joint Gaussian limit follows by the triangular-array CLT on each fixed linear combination (primes beyond \(P^2\) contribute \(o(1)\) variance). The equal Gram matrices give the same Legendre split on both rails.

This Gaussian statement concerns model random signs and a deterministic mod-four colour. It implies no independence between successive prime colours, does not replace actual prime adjacency, and does not identify the nonlinear MRB constant with a tournament count or with Gilbreath's wall.
