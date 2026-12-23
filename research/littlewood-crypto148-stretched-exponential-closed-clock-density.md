# Stretched-exponential sparsity of complete prime clocks

Ordered session 189/223 · directory 000148-forrelation-not-in-ac0p (manifest-only scope). Strengthens 147's O(x/log log x) bound with no conjectural distribution assumptions.

Let d_p=ord_p(2). For any P≥3 and T≥1, the number of primes p∈[P,2P) with d_p≤T is O(T²/log P), since their distinct product divides ∏_{j≤T}(2^j−1) and its logarithm is O(T²). A dyadic partition by order immediately gives
Σ_{P≤p<2P,d_p≤T} 1/d_p = O(T/log P).
Indeed the block 2^(j−1)<d≤2^j contributes O(2^j/log P), and the geometric sum is O(T/log P). For d_p>T, Chebyshev's count of primes gives Σ1/d_p=O(P/(T log P)). At T≈√P we conclude
Σ_{P≤p<2P} 1/(p d_p)=O(1/(√P log P)).
Summing dyadic P≥y proves Σ_{p>y} 1/(p d_p)=O(1/(√y log y)). This is much stronger than the crude logarithmic tail.

A closed clock n≤x either has a prime p>y, in which case p d_p|n because p and d_p are coprime, or it is y-smooth. Thus the total is at most x·O(1/(√y log y))+Ψ(x,y).
For the smooth term take α=1−1/log y, y sufficiently large, and use Rankin's elementary bound
Ψ(x,y) ≤ x^α∏_{p≤y}(1−p^−α)^−1.
Since p^−α≤e/p, the logarithm of the product is O(log log y) (handle the finitely many small primes separately; larger primes use −log(1−z)=z+O(z²)). Therefore Ψ(x,y)/x ≤ exp(−log x/log y+O(log log y)).
Setting log y=√(2 log x) balances the two exponential rates. The closed integers number at most
x exp(−√((log x)/2)+O(log log x)).
This is a stretched-exponential improvement, unconditional. No prime-gap or Artin primitive-root conjecture is used.

Three roots: the earlier finite named-divisor gates in Gilbreath's seed, divisor-board/Ferrers closed clocks, and the asymmetry of short prime-order versus large-prime rails in the modular tables. The key structural move is to charge every low-order prime to the logarithmic height budget of the Mersenne product rather than assume independent prime labels. The result concerns auxiliary closed clocks only; it does not prove integer Collatz descent or a uniform Gilbreath gap bound.