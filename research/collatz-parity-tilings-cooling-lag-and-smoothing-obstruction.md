# Collatz parity tilings cannot supply a continuous height; marked cooling can distinguish joins

Use shortcut T(n)=n/2 for even n and (3n+1)/2 for odd n. The input from the [horned-sphere atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4faead6b7fac62badc11c74121b4bee281406267) is methodological: distinguish intrinsic finite data from what survives their ambient gluing. The [tournament face example](https://github.com/eliottcassidy2000/math/commit/b8738ed632a9217281d9e477db7b779f75265ef4) keeps an entire marked face complex fixed and changes the complement. Here the missing data are the ordinary size end and the synchronized integer return, not an identification of a horned sphere with an exotic smoothing.

## 1. What a parity-only smoothing cannot do

The [Bernstein–Lagarias parity conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf) identifies shortcut T on Z₂ with the one-sided binary shift. At depth r the tiles are r-bit initial words, and quotient edges are the de Bruijn graph: delete the first bit and append either bit. Every edge has a positive integer witness. Any two tiles are connected by a directed path of length r, by concatenating their words. Thus every real-valued nonincreasing height on this finite quotient is constant. More quantitatively, if the height may increase by at most ε on each edge, its oscillation is at most rε. This is sharp: directed distance from 0^r changes upward by at most one on an edge, and its value on 1^r is r.

The infinite analogue is exact. For a continuous real-valued f on Z₂ define ω_r as the maximum difference within any cylinder of length r. If f(Tn) ≤ f(n)+ε on the positive integers, density extends the inequality to Z₂. Given arbitrary x,y, in the shift coordinates concatenate x's first r bits with y's whole tail. The resulting z lies in x's r-cylinder and T^r z=y, so f(y)−f(x) ≤ ω_r+rε. In particular at ε=0 continuity forces f constant, even if strict descent was asked for at only one positive edge. This also rules out continuous descending heights on any **continuous factor** of the parity completion, by pullback. It does not rule out a finer ambient object, a discontinuous parity observable, or an extension which introduces non-parity data. Merely changing a smooth atlas on a fixed underlying topology cannot remove this continuous obstruction.

For contrast, let K be the closure of (n,Q(n)) in (positive integers plus a point at infinity) × Z₂, where Q is the parity conjugacy and the first coordinate uses the one-point compactification of the discrete natural numbers. Its boundary is the full infinity copy of Z₂ (each finite cylinder has arbitrarily large positive representatives); T extends because T(n)≥n/2. A continuous f:K→[0,1], equal to 1 on the boundary, strictly below 1 at each integer and strictly decreasing off {1,2}, would prove Collatz: a sublevel below 1 contains only finitely many integers. Conversely if all integers reach {1,2}, set f(n)=1−2^(-t(n)), t the first hitting time. Every bounded-depth inverse tree is finite (at most two inverse branches per vertex), so f extends continuously with value 1 at infinity. This is an equivalence, not a construction of the needed height independently of Collatz.

## 2. A marked diagonal that forgets order but retains an exact 3-adic clock

Given a fixed parity word w of length k with s odd steps, write
```
2^k T^k(x) = 3^s x + C_w.
```
The standard single residue class modulo 2^k for w follows inductively (adding a bit halves the cylinder), and 3^s is odd. This affine formula maps that cylinder of integers bijectively to the progression 2^(-k) C_w mod 3^s. More explicitly, whenever 2^k y≡C_w mod 3^s, x=(2^k y−C_w)/3^s is integral and belongs to the cylinder: compare x with a known realization of w using invertibility of 3^s mod 2^k. If s>0, C_w is a unit mod 3: only the contribution of the last odd step survives mod 3, and it is a power of 2.

Prepend w and then L_a and L_b halving steps to two fixed positive marked seeds a,b. For s>0, if either seed is divisible by 3, no such lift exists for that seed. Otherwise 2 generates the units modulo 3^s (2 has order 2 modulo 3 and v₃(2²−1)=1, then apply the binomial expansion along successive powers of 3). Each cooling length therefore has exactly one phase modulo P_s=2·3^(s−1). It can be increased by arbitrary multiples of P_s to make the source positive. Subtracting the two phase equations gives the exact rule
```
2^(L_a−L_b) ≡ b/a mod 3^s.
```
The *absolute* phases retain word order through C_w. The *relative* clock forgets that order and retains only s. In particular if a,b then take h_a,h_b steps to a fixed marked common vertex, a pair of lifts reaches that marked vertex at equal total time iff
```
2^(h_b−h_a) a ≡ b mod 3^s.
```
The necessity is immediate by equating k+L_a+h_a and k+L_b+h_b. For sufficiency choose the two phases with the indicated exact difference (not just its residue) and add a common sufficiently large multiple of P_s. Negative exponents here are in the unit group. This is a clock for a *marked arrival*, not a test that no earlier meeting occurred. For s=0, there is no mod-3 restriction and the integer cooling lengths can always be synchronized.

## 3. The adjacent pairs

- (3,4): marked merge 4, costs (3,0). The arm into 3 cannot be prefixed by any positive odd count followed by a cooling run, even alone.
- (10,11): marked merge 10, costs (0,5). Both arms lift separately for every w. Equal arrival is possible with s=1, but not s≥2: 2^5·10−11=309=3·103.
- (31,32): marked merge 8, costs (64,2). Both arms lift separately for every w. No s≥1 synchronizes: the necessary −62 lag is even but 32/31≡−1 mod 3.

The last two pairs have the **same minimum relative clock at one ternary digit** (lag 1 mod 2), but different clocks at two digits (lag 1 vs 3 mod 6). Exactly one ternary digit agrees: 32/31−11/10=−21/310. Their clocks can never rejoin at higher precision. This is independent of how the parities in w are ordered. Crucially the ordinary future arm costs already distinguish them at the first digit: 5 is odd and −62 is even.

Minimal replay, using the actual positive shortcut, in Python:
```python
def orbit(n):
    out = [n]
    while n != 1:
        n = (3*n + 1)//2 if n % 2 else n//2
        out.append(n)
    return out

for a,b,m,ha,hb in [(3,4,4,3,0),(10,11,10,0,5),(31,32,8,64,2)]:
    A,B = orbit(a),orbit(b)
    assert next(x for x in A if x in B) == m
    assert (A.index(m),B.index(m)) == (ha,hb)

for s in range(1,7):
    mod,period = 3**s,2*3**(s-1)
    clocks = [[d for d in range(period) if pow(2,d,mod)*a % mod == b % mod]
              for a,b in [(10,11),(31,32)]]
    assert all(len(c) == 1 for c in clocks)
    assert (5 % period in clocks[0]) == (s == 1)
    assert -62 % period not in clocks[1]
    assert (clocks[0] == clocks[1]) == (s == 1)
```

This turns the transitive-to-intransitive tiling analogy into a separation: the finite parity transition graph is already strongly connected, while a marked integer seam can still carry exact ordered-path and cooling data. Neither finite clock nor the compactification equivalence settles Collatz.
