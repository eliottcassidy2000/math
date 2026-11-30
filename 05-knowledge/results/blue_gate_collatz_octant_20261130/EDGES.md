# Recovering the direction of a Collatz edge from two table entries

**PROVED.** We classify when the reflected multiplication readings along a finite word of signed, accelerated Collatz edges recover the initial residue. The signs and halving exponents are supplied with the word. Results include an exact ambiguity count, the optimal size of an additional distinguishing label, and a finite observation bound for actual positive trajectories modulo 7 and 21. The Collatz convergence conjecture is open.

## The observation

Fix any odd modulus $q\ge3$, write $R=\mathbb Z/q$, $\alpha=1/2$ in $R$, and $J(x)=\alpha-x$. An oriented edge $x\to y$ is observed through two values,
$$
 P=xy,\qquad P^*=(Jx)(Jy).
$$
Both are reconstructed from the [signed-transpose wedge](../ramanujan_collatz_eighth_wedge_20261130/README.md). Its first-blue reflection gives $J$ on each table index, with a transpose. The order of the two **readings** is retained. Each reading itself is symmetric in the edge endpoints. Since $P^*=P-\alpha(x+y)+\alpha^2$, the two readings are exactly equivalent to $(s,P)$ with $s=x+y=\alpha+2(P-P^*)$.

Fix $L\ge1$, signs $\epsilon_i\in\{-1,1\}$ and integers $k_i\ge1$, $0\le i<L$. Take the modular path with given starting residue $x_0$ and $x_{i+1}=(3x_i+\epsilon_i)/2^{k_i}$. A compatible start is another residue giving the same observations under the **same** word. This uses a specified branch at each step of the signed-centre construction. [THM-4792, two sheets and merged centres](../../../01-canon/theorems/THM-4792-two-sheets-mod-odd-m-merged-centre-reflections-unit-shift-and-alternation-classification.md) · [Signed table and halving convention](../chanpak_collatz_norm_clock_20261115/TABLES.md)

## Exact word inverse

Put $g=\gcd(q,2^{k_0}+3,\ldots,2^{k_{L-1}}+3)$. The endpoint sums alone leave exactly $g$ compatible starts. Given one solution $x_0$, the others are $x_0+t$ with $gt=0$ in $R$. Indeed equal sums force the difference at step $i$ to equal $(-1)^i t$. The branch equations then say $(2^{k_i}+3)t=0$ at every step. This proves both directions and allows direct reconstruction by linear congruences.

* If two signs differ, the paired products and sums recover **every** start uniquely. In fact, in addition to all sums, it is enough to read the single difference of ordinary products across any sign change.
* If all signs agree, the pairs recover every start uniquely **if and only if $g=1$**. Otherwise a particular start $x_0$ has exactly the alternatives $x_0+t$ with $gt=0$ and
  $$
                  t(x_1-x_0-t)=0\pmod q.
  $$
  Thus one ordinary product at the first step, together with all sums, contains the entire record.

**Proof.** For an admissible nonzero $t$, let $d$ be its additive order. Equality of the products at time $i$ is precisely $x_{i+1}-x_i\equiv(-1)^i t\pmod d$. Since $d\mid g$, the prime 3 is invertible modulo $d$ and each branch there is $x\mapsto-x-\epsilon_i/3$. When the signs agree these differences alternate, so the first product equation suffices. When the sign changes at $i+1$, the sums differ by $s_{i+1}-s_i\equiv(\epsilon_i-\epsilon_{i+1})/3\pmod d$, a unit. The identity
$$
       P_{i+1}-P_i=(s_{i+1}-s_i)x_{i+1}
$$
distinguishes the two possible starts. In fact the coefficient is a unit at every prime dividing $g$, so this is a linear decoder on the whole ambiguity subgroup. For constant sign and $g>1$, choose any nonzero $t$ of prime order $d\mid g$. The quantity $x_1-x_0$ has unit linear coefficient $-2\pmod d$ as $x_0$ varies, so some start attains $x_1-x_0\equiv t$. The same argument at any single chosen time shows why one isolated product alone cannot always resolve $g>1$, even in a word with both signs.

**Valuation witnesses.** Two valuations differing by one or two already make $g=1$ for every odd modulus. A common divisor would divide $3(2^{|k-j|}-1)$ and is coprime to 3. Difference three first permits a factor 7, as in the two valuations 2 and 5. The single steps at valuations 1, 2 and 3 expose the respective divisors of 5, 7 and 11. This divisibility rule comes from adding the endpoints of a *directed branch*.

## How much information is lost?

For a constant sign the exact number of unordered pairs of distinct starts with identical complete records is
$$
 \frac q2\left(\sum_{d\mid g}\frac{\varphi(d)}d-1\right).
$$
There are $\varphi(d)$ allowed translations of additive order $d$, each passing its one remaining product constraint for $q/d$ choices of $x_0$ because $x_1-x_0$ ranges uniformly modulo $d$. Remove the identity and divide by two. This counts actual collisions, including at nonunits.

The largest number of starts with any *one* record is the product over $p^e\parallel q$ of
$$
 B(p^e,a)=p^{\min(a,\lfloor e/2\rfloor)}
 \begin{cases}2,& e\ \text{odd and }2a>e,\\1,&\text{otherwise},\end{cases}
 \qquad a=v_p(g).
$$
It is the least possible size of an additional label alphabet guaranteeing recovery for this word: index starts within each fibre. The Chinese remainder theorem multiplies the local maxima. For $a>0$, given the sums the initial unknown lies in a class modulo $p^{e-a}$. Its double minus the known first sum must have a prescribed square modulo $p^e$. If its valuation is $j<e/2$, the square roots occupy the two classes $\pm u\pmod{p^{e-j}}$, each containing $p^j$ points before restriction. A class modulo $p^{e-a}$ meets both signs only if $e-a\le j$. For the zero square the roots are all multiples of $p^{\lceil e/2\rceil}$. These counts give the bound displayed above. For even $e$ the zero square attains the bound, and for odd $e$ it does so unless $2a>e$, in which case choose $j=\lfloor e/2\rfloor$. All choices are attainable since $x_0-x_1$ has unit coefficient in $x_0$ locally. The $a=0$ factor is one.

| Modulus | Valuation | Unordered collisions | Largest fibre |
|---:|---:|---:|---:|
| 7 | 2 | 3 | 2 |
| 21 | 2 | 9 | 2 |
| 49 | 2 | 21 | 7 |
| 343 | 17 | 294 | 14 |

At modulus 7 and valuation 2 the plus branch is $x\mapsto2-x$. The ambiguous pairs are $(0,2),(3,6),(4,5)$. At 21 there are three copies of the ambiguity: the sum determines the start modulo 3. At 49 a sevenfold ambiguity arises from square-zero displacements. These are counts of residue observations; no tournament exclusion is inferred from a shared modulus.

## Finite positive integer trajectories and density

Take the usual plus sign at every step. Sample positive odd starting integers in natural density, recording their actual $k_i=v_2(3x_i+1)$. For $d\mid q$, let $\rho_d$ be zero if $2^k\equiv-3\pmod d$ has no positive solution. Otherwise let $k_*$ be its smallest positive solution and $h=\operatorname{ord}_d(2)$, and put $\rho_d=2^{-k_*}/(1-2^{-h})$. The following statements use only $d>1$.

1. For every odd $q$, the mean number of **other** compatible residues after $L$ steps is
   $$
           \sum_{1<d\mid q}\frac{\varphi(d)}d\rho_d^L .
   $$
2. For squarefree $q$, the natural density of starts with any ambiguity is
   $$
          -\sum_{1<d\mid q}\mu(d)\frac{\varphi(d)}d\rho_d^L .
   $$
   In particular this density equals $\frac67(\frac27)^L$ for both 7 and 21.

For any fixed finite valuation word of total $K$, the permitted odd starts form one class modulo $2^{K+1}$. One proof is to run the inverse equations $x_i=(2^{k_i}x_{i+1}-1)/3$ backwards from any odd terminal value modulo the required powers of two. Odd terminal values give the same start class at modulus $2^{K+1}$, and each intermediate value is odd. The same observation works for prescribed mixed signs. Thus every modular start for a finite word has positive integer representatives. In the plus case the weight of the word among odd starts is $2^{-K}$, independently of $x_0\bmod q$ by CRT. These cylinder weights sum to one at fixed $L$, so limits from finite menus give the natural densities. This is the finite-valuation form of the parity coding studied by Bernstein and Lagarias. [Bernstein–Lagarias, *The 3x+1 conjugacy map*](https://websites.umich.edu/~lagarias/doc/bernstein.pdf)

Average the ordered collision formula over these words for statement 1. For a prime factor $p$ of squarefree $q$, an alternative in that coordinate exists exactly when all the valuations are resonant modulo $p$ and the start fails to equal the fixed point $-1/6$ there. The prime 3 is never resonant. Intersections over the primes of $d$ therefore have density $(\varphi(d)/d)\rho_d^L$. Inclusion–exclusion gives statement 2. In particular the tail tends to zero exponentially for every fixed odd modulus. This is a statement about deciphering a residue.

**Uniform stopping for positive inputs when $5\nmid q$.** Every positive odd starting integer eventually has a unique compatible residue from its finite observations if and only if $49\nmid q$. For the positive direction, one occurrence of $k=1$ is enough because its possible divisor is 5. While all valuations are at least two, $x_{i+1}-1\le(3/4)(x_i-1)$. Choose any $N\ge0$ with $(3/4)^N(x_0-1)<1$. If valuation one has not occurred, then $x_N=1$. Take one further observation of $1\mapsto1$ at valuation two. An alternative displacement has order dividing 7 and square zero modulo $q$. A nonzero residue of order 7 is square zero exactly when $49\mid q$. This proves recovery by $N+1$ observations. Conversely if $49\mid q$, already $x_0=1$ has seven compatible starting residues at every finite length. These alternative residues have positive representatives for each finite record; the representative can change with its length. The condition $5\nmid q$ is part of the theorem.

The finite replay checks the collision count, maximal fibre, sum-only multiplicity and opposite-sign decoder for every word of lengths one to three in a six-branch menu at each odd modulus through 105, plus higher prime-power controls. Run `python3 -B EDGE.py` from this directory.
