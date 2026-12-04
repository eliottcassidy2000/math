# The two-square repair as a sparse graph, and what Collatz preserves

This follows [the six-to-five test with 4D+1](../tetrahedral_six_prefix_five_repairs_20261204/README.md), [sparse positive square-sum paths](../square_sum_elementary_sparse_path_cycle_bounds_20261019.md), and the [8–9 square-sum comparison of Collatz guards](../chanpak_middle_out_square_sum_20261122/SQUARE-SUM.md). The older “raw edge” results test whether two successive labels *add to a square*. Here the predicate is that one lifted label *is the sum of two squares*. They are different, and the sign sheet accounts for the difference.

## 1. Sparse graph dictionary

Let Q_X be the graph on 0,...,X with directed edges u→v for v-u a positive square. Use three copies of the vertex set when reading exactly two edges and include a zero-increment edge between successive copies if a zero square is allowed. An edge u→v is literally the square-sum contact between labels -u and +v in the signed square-sum graph. Replacing the positive middle label by the same magnitude on the negative sheet makes two edges encode sum of two squares. In the ordinary square-sum graph the two successive reflections R_a(x)=a²-x instead compose to a translation by a **difference** of squares. The sheet sign change is necessary.

The repair N_D=4D+1 has a two-edge witness 0→a²→N_D precisely when it is a sum of two squares. For the tetrahedral exit test, put Δ(j)=j(j+1)/2. If D=Δ(x)+Δ(y), then
    4D+1=(x+y+1)²+(x-y)².
Conversely order the absolute square roots a>b≥0; odd N_D implies opposite parities, so x=(a+b−1)/2 and y=(a−b−1)/2 are nonnegative integers. At D=5 the lifted endpoint 21 has no such witness, and at D=4 the endpoint 17 has witness 0→1→17.

Each transition layer uses sum_{a≤√X}(X+1−a²)=(2/3)X^(3/2)+O(X) positive edges, rather than Θ(X²). Its reachable endpoint set is also sparse: by the [Landau–Ramanujan theorem](https://doi.org/10.1016/j.exmath.2025.125721), the proportion of D≤X passing the test tends to zero, with count asymptotic to 2K X/√log X, K the Landau constant. Indeed every odd sum of two squares is 1 mod 4, and the even norms through Y are in bijection with all norms through Y/2 by multiplication or division by the norm of 1+i, i.e. by 2. So the count is B(4X+1)−B((4X+1)/2), up to the single D=0 endpoint. This is a limitation of the five-term chart, not evidence of counterexamples to Pollock.

## 2. The branch rule is a 3-adic toggle, not preservation

Use the ordinary shortcut C(D)=D/2 for even D and (3D+1)/2 for odd D. For N=4D+1 the next lifted label is either (N+1)/2 or 3(N+1)/2. Thus the two numerical candidates are M=2D+1 and 3M. By Fermat’s two-square criterion, at most one is a norm; exactly one is a norm iff all primes p≡3 mod4 other than 3 occur to even exponent in M. Which branch passes is determined by the parity of v_3(M). These are the two possible numerical tests, not two actual outgoing Collatz moves.

After an odd shortcut, the new N is divisible by 3. If the next odd shortcut follows after an even number of halving steps (zero included), its output has v_3 exactly 1 and fails. Indeed on the halving branch N−1 is divided by 2. Starting from N≡0 mod3, after h halvings N≡1−2^(−h) mod3; at the next odd shortcut, its factor (N+1)/2 is divisible by 3 iff h is odd. For the minus shortcut (3D−1)/2 on odd D, the same address becomes (3N−5)/2, always a unit mod3 on that branch. This is a genuine signed asymmetry, not a prediction about convergence.

For example 7→11→17→26→13 gives lifted labels 29,45,69,105,53: pass, pass, fail, fail, pass. In particular the familiar 7→11→17 pair of consecutive odds attempts to use a repair twice and the second one breaks at v_3(69)=1. The result concerns the norm test, not preservation of ordinary square-sum edges.

## 3. A full finite-word separation theorem

Fix **any** shortcut parity word e_0,...,e_(k−1), and take its unique address D=d mod 2^k, as in [Lagarias's parity-vector framework](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf). Write
    C^j(D)=(3^s_j D+b_j)/2^j,
where s_j counts odd bits and b_(j+1)=3^e_j b_j+e_j 2^j, b_0=0. On this dyadic address, N_j(D)=4C^j(D)+1 is an affine integral progression with slope 2^(k-j+2)3^s_j in the free integer coordinate. Define the forced-3 test at time t: if N_t(d) is nonzero modulo 3^s_t, its valuation below s_t must be even. If it is zero modulo 3^s_t, a deeper even valuation is always possible. Include s_t=0 as unrestricted.

**Theorem.**
1. Every finite parity word has arbitrarily large starts for which all k+1 norm tests fail.
2. For any one specified time t that passes the forced-3 test, there are arbitrarily large starts with the same parity word for which the norm test passes at t and fails at every other observed time. In fact there are ≫ X/log X such starts in [X,2X] for each fixed word and time.

Proof. As rational functions of D, the roots of the affine N_j are distinct: their negatives are (4b_j+2^j)/(4·3^s_j). The increment of this latter expression is 2^j(4e_j+2−3^e_j)/(4·3^s_(j+1)), strictly positive for either choice of e_j. For each desired failure at j choose a distinct prime p_j≡3 mod4, greater than 3 and not dividing any numerator of these finitely many root differences or their denominators. Infinitely many such primes exist. Prescribe N_j(D)≡p_j mod p_j². This is a soluble linear congruence, forces v_(p_j)=1, and leaves every other observed N_i a unit there. Combine with the dyadic address by CRT. This proves (1).

For (2) also refine the address at 3 so that N_t(D) has one fixed even valuation 2h, which is possible exactly under the stated test. If the valuation is already fixed and even, no extra refinement is needed; otherwise choose any even 2h≥s_t and prescribe a unit after scaling at that level. After the combined CRT refinements, N_t(D)/3^(2h) is an integer affine progression. Its step has prime divisors only 2,3 and the chosen p_j. Its initial value is coprime to each of them: N_t is odd, the 3 valuation is exact, and all distinct-root tests forced units at the p_j. Moreover dividing by 3^(2h) preserves N_t≡1 mod4. Thus the progression contains ≫X/log X primes corresponding to starts D in [X,2X], by the prime number theorem in a fixed reduced progression. Each resulting positive N_t is a square times a prime congruent to 1 mod 4, hence a norm, while the explicitly assigned failures remain. If the forced valuation is odd, (2) is impossible by the two-square criterion. No result about simultaneous success at two or more prescribed times is asserted.

For the word 1110, start 7 gives pattern pass,pass,fail,fail,pass. Start 23 gives all failures, and 1591 gives success only at time one: N_1=9549=30²+93². Times two and three cannot pass anywhere on this word by the consecutive-odd rule. These examples and the theorem show why a short parity or square-sum address cannot decide the five-term repair even in a sparse, very structured graph.

## Exact checks

```js

function T(x){return x%2?(3*x+1)/2:x/2;}
function sq(n){for(let a=0;a*a<=n;a++){let b=Math.sqrt(n-a*a);if(Number.isInteger(b))return [a,b];}return null;}
const walk=(x,k)=>{let a=[x];for(let j=0;j<k;j++)a.push(T(a.at(-1)));return a;};
const ex=[5,7].map(x=>walk(x,5).map(y=>[y,4*y+1,sq(4*y+1)]));let ctr=[];
for(let t of [-1,0,1,3,4])for(let d=7;d<1000000;d+=16){let a=walk(d,4);if(a.slice(0,-1).map(x=>x%2).join('')!=="1110")continue;
if(a.every((y,i)=>!!sq(4*y+1)===(i===t))){ctr.push([t,a,a.map(y=>4*y+1),t>=0?sq(4*a[t]+1):null]);break;}}
console.log({ex,ctr});

```
