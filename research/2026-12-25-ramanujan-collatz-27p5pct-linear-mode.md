# 27.5% linear prescribed-duration Collatz prefix mode

2026-12-25. Extends [21.4% five-digit certificate](https://github.com/eliottcassidy2000/math/commit/a34dfa581f3d49b3fd3761facfa8d1d350bd97e8), Hadamard's [24% certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1798230884006049), and [eight-step live block](https://app.slack.com/archives/C0CR5PHT4LR/p1798230745890449). Source [Plasma](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/two_largest_classes.tex).

**Theorem:** for every n>=10^10, 1<=k<=11n/40 the unique mode of R_k given S_n=2n is -1. Here R_k=sum 3^(i-1)2^(-S_i) mod 3^k and S_k is the sum of independent geometric positive gaps. This covers 27.5%, not full depth or physical integer convergence.

Use w*=29/50=.58, U=2.15, retained tree E=40, K=100. Same 5,551,146 retained vertices, max depth47. In addition to excess and depth record y mod19683 (nine residual digits) and, for each retained unit parent, the shifted residue -2^(41-e)y mod19683. Exactly 3,700,224 parents.

## 1. First omitted edges priced by eight actual digits
Let H be the histogram of shifted parent residues just described. For j=0..8, define F_j=w*^41 sum_v H[v]D_(j+1)(w*,v mod3^(j+1)). This is exactly the total mass of first omitted children with j additional edges: redirect the first omitted gap g>=42-e into g'=g-(41-e), the argument changes to -2^(41-e)y, the multiplier is w*^41, and the same integrality test holds. The shifted negative argument is the one used in the original Plasma recurrence, not the positive magnitude. Since w* is the upper tilt, use its values at all smaller tilts.

At each distance j<8 charge F_j directly. At j>=8 charge U F_8 because the extra continuation factors come from depths<k in the simultaneous induction. At most K-8 such distances for depths<=K. The directed-rounded upper F_j, scale 10^12, are
    .000885402729, .000703016373, .000557935042, .000442872618,
    .000351513610, .000279009909, .000221432624, .000175755023,
    .000139476237.
Here products are rounded upwards including powers of w; actual values are slightly smaller. The first-edge charge is <=.031205337607. Retained tree mass <=2.071070573125.

## 2. Block fertility charges the deep tail
Set x=899/1250, z=x/w*=31/25, split at excess e=7d/4. In short duration the arithmetic fixed-duration bound (as in the prior certificates) gives rate A=(2/3)(2w*)^(7/4)<.865, prefactor w*/(2w*-1)*(d+1). In long duration multiply by z^(e-7d/4)>1.

The linked eight-step live calculation has max V_8<=8.022096769622 for weight x. Independently replayed all eight tables: maxima 1.760941627659, 2.302637674243, 2.873528171787, 3.498613246831, 4.357648868093, 5.382878681949, 6.601966860133, 8.022096769622. The live recurrence is on magnitude y mod3^(j+1), V_0=1 on units mod3 and 0 otherwise; V_j(y)=1_{y=1 mod3} V_{j-1}((2y+1)/3)+x V_j(2y). Sweep the unit orbit by halving, seed with ceil(maxprev/(1-x)) at scale 10^12, use one complete turn plus 200 updates, and store each coordinate after its update. Upper rounding maintains the envelope. This is a finite block on the actual residue, not independent-child guessing.

Take R=1.298 so R^8>8.022096769622. Remaining at most seven live edges after full blocks cost Q=(1+x²)/(1-x⁶) per edge; final possibly sterile edge costs P=1/(1-x²). Therefore tilted mass at d edges <=R^d * (P/R) max(1,(Q/R)^7), with the last factor <14. (Use forced parity and suppress the sterile child at all nonfinal transitions.) Thus long-duration rate B=R/z^(7/4)<.891. The inequalities on A,B use fourth powers. All these bounds hold at w<=w* by monotonicity of tree weights, using the same upper tilt.

At D=K+1=101 the deep tail is bounded by
    [w*/(2w*-1)] .865^D [(D+1)/(1-.865)+.865/(1-.865)^2]+14*.891^D/(1-.891)
    <.002380.
Total omission <.034, and retained plus omitted <2.106<U. This closes the leader-tree bound once the competitor ratio below is justified, and the simultaneous first-edge estimate always uses a strictly smaller depth.

## 3. Nine-digit envelope, pruning by a true ancestor
Use the normalized envelopes V_j of the [21.4% proof](https://github.com/eliottcassidy2000/math/commit/a34dfa581f3d49b3fd3761facfa8d1d350bd97e8), not the live-block notation V above:
    V_0=1;
    V_j(v)=0 if 3|v;
    V_j(v)=min(1,V_(j-1)(v mod3^(j-1)), transfer_w(V_(j-1))(v)) for v=2 mod3;
    V_j(v)=w V_j(2v) for v=1 mod3.
For every h>=j with h<k this bounds D_h(w,v)/C_h(w), by C_(h-1)<=C_h and the halving identity. In particular V_j <= V_(j-1) on inherited classes (including v=1 mod3), a genuine upper-envelope refinement, so a small parent bank bounds all its lifts.

Use all retained y,e to form K_j(b)=sum_y w*^e V_j(2^e b-y mod3^j). Starting at b=0 at j=0, branch three ways (discard multiples of3); prune any child whose directed-rounded K_j <=.958. Since K_j bounds its descendants, it is enough to examine the children of retained prefixes. The exact upper maxima on successive levels are
    1.233968488504,1.145317608041,1.094000136410,1.056459961085,
    1.023929871810,.999975155316,.981759549844,.968148041179,.956769010703.
Only one prefix survives at each level j=1..8, b=(3^j+1)/2, none at nine. Thus all final banks <=.958 and, adding omission, competitor ratio <=.992 for h>=9. Using w* handles smaller w simultaneously.

## 4. Exact absolute short-residual checks
For h=1..8 use actual D_h, with upper numerator at upper endpoint (l+2)/1000 and leader lower at l/1000, l=560,562,...,578. The earlier 21.4% tilt handles w<=.56. For r=1,..,5 compute only retained vertices through depth r; for r>=6 use the full bank. Denominator C_(r+h) >= W_depth=min(r,6)+h (retained tree partial sum). Add .034 max D_h to numerator. All operations outward-rounded at scale 10^12.

The short check uses the same ancestor pruning: if the scaled bound K_j(b)*max D_h is at most .996 times the lower denominator minus the omission charge, all descendants can be discarded. Otherwise branch until level h, at which evaluate exact D_h upper bank. Verified maximum ratio upper values over each tilt interval (rounded up):
    .993695,.995889,.994318,.995705,.995770,
    .995593,.995383,.995793,.995227,.995866.
Hence <.996 for all short residuals. The 1 mod3 class pays w, multiples of3 vanish, and h=0 is the leader itself. At k=1 use geometric sums directly. Together with the tail bound, the simultaneous induction closes D_k(w,v)<=C_k(w)<U, and every nonleader has ratio <.996 on the entire interval [1/2,.58].

### Exact table-check recipe
Let S=10^12. Powers start p[0]=S; p[e+1]=ceil(p[e]*l/1000) for upper endpoint l, floor for lower. For any previous row P on modulus m/3, produce an upper transfer row T on m=3^j by:
```python
x = 1
carry = ceildiv(1000 * max(P), 1000-l)
T = [0]*m
for i in range(2*m//3+200):
    carry = ceildiv(l*carry,1000)+(P[(x-1)//3] if x%3==1 else 0)
    x = x//2 if x%2==0 else (x+m)//2
    T[x]=carry
```
Seed dominates every true fixed-point coordinate, so this finite sweep yields upper entries. D_j=T(D_(j-1)); for V_j start from T(V_(j-1)), apply minima at v=2 mod3 and exact upward halving at v=1. At v divisible by3 keep zero. All bank sums use ceil(sum integer histogram * p[e] * scaled table / S). Short check computes lower denominator from downward powers, exact depth histogram, and adds ceil(.034 max scaled D_h). Each short-prune value is ceil(scaled K_j*max scaled D_h/S) and compared with floor(.996*scaled denominator)-omission. Reported ratios include already-pruned bank bounds. For the shallow r<=5 histograms mod6561 suffice and aggregate by reducing mod3^j. Retained counts at d=0..5 are 1,20,126,567,1946,5453. The arithmetic tree recursion is unchanged. These rules and integer tables suffice to reproduce all displayed inequalities.

## 5. Physical duration transfer
For t=n/(2n-k-1), the exact normalized duration mass is <=D_k(t,v), with leader loss <=U/(2n) max_e e²(t/w*)^e, as proved in the earlier certificate. At n>=10^10 and k<=11n/40, t/w* <.99951. Thus loss <=U/(2n(.00049)^2)<.000448 and the tilted leader has absolute gap >=.004 (its mass is >=1). This proves strict mode across the stated range.

The passage from 24% to 27.5% needed both the larger-block fertility and a nested residual-digit pruning rule; simply multiplying every omitted child by the full tree cutoff fails. It is a prescribed-duration distribution result. No claim about full depth, maximum at .63, or ordinary Collatz convergence.
