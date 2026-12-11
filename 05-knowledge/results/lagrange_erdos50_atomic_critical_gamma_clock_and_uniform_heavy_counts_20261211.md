# The atomic prime-jump law approaches the critical line with a gamma clock

**Proved.** Approach the critical selection probability 1/p from the
atomic side: use independent p^(-beta) marks, beta=1+e, and positive
jumps a_p=O(p^(-alpha)), alpha>0. For a label A sampled by its probability
mass w_A, put Z_beta=prod_p(1−p^(-beta)). Then as e→0+, jointly,

    (x_A, e log(Z_beta/w_A))  ==>  (X_1, E),

where X_1 has the critical log-jump law and E is an independent
mean-one exponential. The scaled logarithms of the selected primes
have a Poisson limit of intensity exp(−y) dy/y; their ranked
proportions have the Poisson–Dirichlet(0,1) law. Counting heavy *labels*
rather than sampling mass gives a second statement: the heavy-atom
asymptotic is uniform up to the critical line after the empty-atom
mass Z_beta is taken out. For logarithmic jumps the labels are distinct,
so they are actual atoms.

## 1. Size-weighted labels: the exponential clock

Let n_A=prod_(p in A)p and S_e=e log n_A. With a=p^(−1−e),
b=p^(−1−(1+t)e), its Laplace product at t≥0 uses 1−a+b.
The pointwise comparison

    (1−a+b)/[(1−a)/(1−b)] = 1+b(a−b)/(1−a)

has log-sum O_t(e), since a−b≤t e a log p and
sum_p (log p)/p² converges. Therefore

    E exp(−t S_e)
      = [zeta(1+(1+t)e)/zeta(1+e)](1+O_t(e))
      = 1/(1+t)+O_t(e).

The same limit holds after conditioning on any fixed head of primes,
whose contribution to S_e vanishes. The position x_A is approximated
uniformly by a fixed head in expectation, since
sum_(p>Y) a_p p^(−beta) tends to zero uniformly in beta≥1.
This gives independence from the limiting critical position.

Now w_A=Z_beta / prod_(p in A)(p^beta−1). Thus
e log(Z_beta/w_A)−beta S_e = e sum_(p in A) log(1−p^(−beta)),
whose absolute expectation is O(e), uniformly by a reciprocal
prime-square sum. This proves the claimed mass clock. For every fixed
t>0, the probability mass on labels with
w_A≥Z_beta exp(−t/e) tends to 1−exp(−t).

## 2. The prime contributions, before summing

On a compact subinterval [a,b] of (0,infinity), the expected number
of marks with e log p in that interval converges to
integral_a^b exp(−y)dy/y, by partial summation of the prime reciprocal
sum. The largest individual probability in the interval tends
to zero. Independence then gives the Poisson limit on disjoint
intervals, hence for the point process away from zero. The expected
mass of scaled log contributions below a is O(a); above b it is
O((b+1)exp(−b)), from partial summation and
sum_(p≤X)(log p)/p=O(log X). Thus total and ranked contributions
converge jointly; conditioning on fixed head primes again has no
effect and proves their joint independence from X_1.

For clarity, the normalized descending Poisson jumps here have the
usual Poisson–Dirichlet(0,1) description. One can read the independence
from total without invoking it: the total of the Poisson process is
exponential by its Laplace integral. In k successive size-biased draws
of jumps y_i, the Poisson insertion formula times the successive
size-bias factors gives joint density

    exp(−T) / prod_(i=1)^k (T−sum_(j<i)y_j)

in y_1,...,y_k and the remaining mass s=T−sum y_i. Indeed the
intensity exp(−y_i)/y_i cancels the numerator y_i of each selection
probability, and the remaining unselected process has its original
exponential total by the Poisson insertion formula. Changing to T
and the k fractions y_i/(T−sum_(j<i)y_j) gives precisely
exp(−T) times independent uniform stick fractions. Ranking those
sticks gives the stated proportions.

## 3. Counting rather than sampling mass, uniformly in beta

Set c_p=(p^beta−1)^(1/beta), and for beta>1 define Y=(Z_beta/u)^(1/beta).
The cutoff w_A≥u is exactly prod_(p in A)c_p≤Y. The same latter height
can be used at beta=1 even though individual masses are then zero.
For all beta≥1 one has p−1≤c_p≤p. The
[effective prime-address height proof](lagrange_erdos50_effective_prime_address_count_and_growing_head_law_20261211.md)
therefore works uniformly for this family of heights. Here are
the places where uniformity matters.

- The true count is O(Y) at once by c_p≥p−1. On replacing c_p by p
  beyond the initial prime head, the modified count in a fixed
  head class begins with an ordinary squarefree count coprime to
  the head primorial, at cutoff Y/prod_(p in head)c_p.
- Summed absolute squarefree errors are bounded by 4^pi(y) sqrt(Y),
  since ∏_(p≤y)(1+c_p^(-1/2))≤2^pi(y).
- Deleting marked primes to bound the omitted log tail costs
  factors 1/c_p≤1/(p−1), and every log(p/c_p) is bounded by
  log(p/(p−1)). Hence the same exponential tail and sandwich
  bounds apply with universal constants.

The main coefficient is
C_beta=prod_p (1−1/p)(1+1/c_p), and the independent growing
head has probabilities 1/(1+c_p). Explicitly the label count is

    C_beta Y + O(Y/(log Y log log log Y)),

uniformly for beta≥1 and Y large; the joint normalized-height/head
error from the cited proof is unchanged. This strengthens
[Nemenyi's fixed-beta heavy-label law](https://github.com/eliottcassidy2000/math/commit/9cbe3207ea402f89d947e371b898272b6e1a78b0)
under a cutoff that changes with beta. Its coefficient kappa_beta in
the unrenormalized cutoff is Z_beta^(1/beta) C_beta. In particular
C_beta→1 as beta↓1, by dominated convergence in the Euler product.
The independent-head probabilities converge to 1/p even in total
variation on the whole space of mark sequences: their coordinatewise
differences are bounded by 1/p², so sum to o(1) by dominated
convergence and can be coupled simultaneously.

At the threshold u=Z_beta exp(−t/e), these results distinguish two
reads. There are asymptotically exp(t/(beta e)) heavy labels, with
the critical position law when counted uniformly; when weighted by
their masses they contain asymptotically 1−exp(−t) of all probability,
and their conditional positions also have the critical law by
Section 1. This is a transition between labelled mass statistics,
not a new pointwise derivative statement at beta=1.

## Numerical replay of the Laplace comparison

Check the displayed Euler-factor identity for 115,104 prime/parameter
choices, and evaluate the zeta-ratio comparison at four distances from
criticality. The analytic estimates, not the numerical truncation,
prove the limiting statement.

```js
const N=100000,bad=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++)if(!bad[p]){P.push(p);if(p*p<=N)for(let j=p*p;j<=N;j+=p)bad[j]=1}
function zeta(s){
 let z=0;for(let j=1;j<=N;j++)z+=j**(-s);
 return z+N**(1-s)/(s-1)-.5*N**(-s)
}
let algebra=0;
for(const p of P)for(const e of [.2,.05,.01,.002])for(const t of [.5,1,3]){
 const a=p**(-1-e),b=p**(-1-(1+t)*e);
 if(Math.abs((1-a+b)*(1-b)/(1-a)-(1+b*(a-b)/(1-a)))>1e-14)throw Error("Euler identity");
 algebra++;
}
const rows=[];
for(const e of [.2,.05,.01,.002]){
 const row=[e];
 for(const t of [.5,1,3]){
  let c=0;for(const p of P){const a=p**(-1-e),b=p**(-1-(1+t)*e);c+=Math.log1p(b*(a-b)/(1-a))}
  const val=zeta(1+(1+t)*e)/zeta(1+e)*Math.exp(c);
  if(Math.abs(val-1/(1+t))>3*e)throw Error("Laplace error");
  row.push(Number(val.toFixed(8)));
 }
 rows.push(row);
}
console.log({algebra,rows});
```
