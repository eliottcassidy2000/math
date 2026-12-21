# Which rungs can be a first completion of an e=2 timer?

For p≥5, write M(n)=max_{1≤i≤n}(i+v₂(i)). The [exact completion clock](https://github.com/eliottcassidy2000/math/blob/66aba311e0022e1b595d975b058835e63b497699/research/riemann-e2-completion-collision-ruler-plateau.md) is 3+M(T) for T≥2. The set S of values of M (temporarily allowing n=1, harmless for asymptotics) has natural density
```
ρ = 1 − sum_{r∈S} 2^(−r) = 0.35098134585300733…
```
Its counting function satisfies A(x)=ρx+O(log x), and that logarithmic scale is sharp. At dyadic endpoints more precisely
```
A(2^k) = ρ 2^k + ρ(k+1) − 1 + O(log(k+2)).
```
This counts distinct possible completion rungs, not the distribution of the extra delay over seed heights. The split ternary timer, by contrast, skips only one of six eventual residue classes.

## A clipped-copy identity

Let B(x) count strict record *positions* n≤x of n+v₂(n), while A(x) counts their *values* at most x. Put b_k=B(2^k−1). For 1≤i<2^k one has v₂(2^k+i)=v₂(i), and for n<2^k one has n+v₂(n)<2^k (apply v₂(n)=v₂(2^k−n)<2^k−n). Thus M(2^k)=2^k+k and
```
M(2^k+i) = 2^k + max(k,M(i)).
B(2^k+i) = b_k + 1 + max(0, B(i) − A(k))   (0≤i<2^k).
b_(k+1)  = 2b_k + 1 − A(k),                 b_0=0.
A(2^k)   = b_k   for k≥1.
```
A newly attained value in the shifted block must be a strict record of the original block above the cutoff k. The equality for A uses that all records before position 2^k have values below 2^k and position 2^k jumps past that endpoint for k≥1.

Since A(k)≤k, the series Σ_(k≥0)(1−A(k))2^(−k−1) converges and equals lim b_k/2^k by the recurrence. Interchanging the nonnegative summands of Σ A(k)2^(−k−1) counts each r∈S with total weight 2^(−r), giving ρ. The omitted tail satisfies the useful exact identity
```
b_k − ρ 2^k = Σ_(j≥0) (A(k+j)−1)2^(−j−1).
```

## Uniform logarithmic error, without adding a logarithmic cost per digit

If the remainder i is large enough that B(i)≥A(k), the B error at 2^k+i differs from its error at i by
```
b_k+1−A(k)−ρ2^k = Σ_(j≥0)[A(k+j)−A(k)] 2^(−j−1).
```
This is between 0 and 1 since the increment of A is between 0 and j and the weighted mean of j is 1. If B(i)<A(k) then i<k: already B(k)≥A(k), because each record value is at least its position. In this case the error at 2^k+i is O(k) directly from the tail identity and i<k. Iterating by deleting the largest set bit of x costs at most 1 at each nonterminal stage, with terminal cost O(log x). Hence B(x)=ρx+O(log x). Record positions and record values differ by at most floor(log₂ x) for positions ≤x, so A(x)=ρx+O(log x) too. Substituting this last estimate into the exact dyadic tail gives ρ(k+1)−1+O(log(k+2)) and proves sharpness since ρ>0.

Checked the clipped-copy formula at all 1,048,576 positions through 2^20. The first unshifted attained values are 1,3,6,7,11,14,15,20,22,23,27,30,31. For the decimal, enumerating r<60 in the density series leaves a remaining weight at most 2^(−59). The printed approximation is rounded in ordinary floating point; the series gives a direct certified interval by exact dyadic addition. Removing n=1 and shifting by 3 returns the actual completion set and changes neither the density nor the stated uniform sharp error scale.
