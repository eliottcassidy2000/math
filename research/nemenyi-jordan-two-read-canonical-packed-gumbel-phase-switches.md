# Two-read packed edge: canonical Gumbel crossover, marked phase changes, and the hidden parity bias

Continue the [exact packed parity residual recurrence](https://github.com/eliottcassidy2000/math/blob/a9f32d951c6d89b3e2d868c10d34febf4c60346c/research/nemenyi-jordan-two-read-packed-parity-residual-pressure.md). For q=e^(−epsilon), let R_d be the normalized optional-bit-free two-read series, E_h=R_(2h), O_h=R_(2h+1), E=lim E_h, O=lim O_h. The packed residual pressure B≈4.28673 is shared by E,O, but their coefficients differ. The following is the moving **canonical** crossover, with marked tail resolution. It is not yet a fixed-residual-mass coefficient ratio.

For epsilon→0 and d→∞, write s=epsilon*d−log(2/epsilon). If s→s0 finite, the ratio of R_d(e^−epsilon) to the corresponding stable parity series converges to

    exp(−exp(−s0)).

The same holds with the optional bit restored, since it contributes 1+q^(d+1). For even d=2h there is more information:

    O_h/E_h = 1+epsilon*(exp(−s0)+1/2)+o(epsilon),
    O/E     = 1+epsilon/2+o(epsilon).

Thus the terminal parity bias survives one order below the common Gumbel law. The optional bit at the moving edge has probability asymptotic to epsilon*exp(−s0)/2, distinct from the independent c-color scale epsilon/c.

## Transfer and phase equilibration

Put u=q^(2h), A=(1−u)^−3, C=(1−qu)^−3. The column vector (E_h,O_h) is obtained from (E_(h−1),O_(h−1)) by

    T_h=[[A,A*u],[C*A*u,C*(1+A*u²)]].

For r_h=O_h/E_h we get the increasing map r -> C/A*r/(1+u*r)+C*u. Its displacement from r is

    u*(C + (((C/A)-1)/u + C*u)*r − r²)/(1+u*r).

For u<=delta and small epsilon, the coefficient of r in the numerator is O(delta+epsilon) and C=1+O(delta). Therefore for any fixed eta>0, all maps in a sufficiently late region preserve [1−eta,1+eta]; outside it they move toward it by at least c_eta*u until entering. This follows directly from the displayed quadratic and monotonicity (the positive root is within eta/2 of 1; for r above 1+eta the ratio of the negative quadratic to 1+ur is bounded away from zero in magnitude). At a fixed positive x=2h epsilon the ratio has finite positive upper/lower bounds given by the row-entry ratios of T_h. The accumulated u between any fixed late x and the moving edge tends to infinity. Thus r_h→1 uniformly from the edge onward.

The sharper approximation in the same region is r*_h=1+2u_h+epsilon/2. Substitution into the displayed ratio map, using u_(h−1)=u_h exp(2epsilon), gives a residual O(u_h³+epsilon*u_h²+epsilon²*u_h). Its first-order change is −4epsilon*u_h on both sides. Start the comparison at u_h approximately K epsilon log(1/epsilon) for a sufficiently large fixed K. Both ratios now lie in [1/2,2], and the exact map derivative with respect to r is (C/A)/(1+u*r)²<=1−c*u. Between this start and any finite centered edge, the sum of u is (K/2+o(1)) log(1/epsilon), so the initial error contracts to o(epsilon). The sum of residual errors over **the entire remaining tail** is O(epsilon² log³(1/epsilon))=o(epsilon), by geometric summation. This proves the stated first-order parity bias at the cutoff and at infinity. For odd d, shifting the cutoff one site changes s by epsilon only.

## Gumbel and two independent named rare processes

At the cutoff of even depth 2h, epsilon*2h−log(2/epsilon)→s0, so u_h~epsilon*exp(−s0)/2. For subsequent h',

    T_(h')=I+u_(h') M+O(epsilon*u_(h')+u_(h')²),
    M=[[3,1],[1,3]],
    sum_(h'>h)u_(h')→exp(−s0)/4.

The total norm of errors tends to zero. Replacing each ordered factor by exp(u M) costs O(sum u²) and yields exp(M exp(−s0)/4). The equilibrated input vector is proportional to (1,1)+o(1); the common eigenvalue of M on (1,1) is 4. Hence either terminal parity coordinate grows from the cutoff by factor exp(exp(−s0)), proving the Gumbel law. The odd cutoff follows as noted. Both extreme regimes follow by monotone comparison with finite s cutoffs separately on each parity; the optional bit is negligible when s→+infinity and is bounded by a factor of 2 when s→−infinity.

The positive transfer has a literal event interpretation. A factor A or C represents three independent separator counts. The u offdiagonal terms switch the parity phase once; the u² branch in the bottom-right switches twice. Mark separator units by z and switch events by y, replacing A,C by (1−zu)^−3,(1−zqu)^−3 and each explicit u by yu. In the moving tail the marked matrix is

    T_h(z,y)=I+u_h(3z*I+y*J)+O(epsilon*u_h+u_h²),
    J=[[0,1],[1,0]].

The error is uniform for bounded nonnegative z,y. The normalized joint tail generating function, with final parity fixed, tends to

    exp((3(z−1)+(y−1))*exp(−s0)/4).

In particular the separator count and genuine phase changes converge jointly to independent Poisson variables with means 3exp(−s0)/4 and exp(−s0)/4. Replacing z,y by separate fugacities in any finite collection of disjoint centered intervals gives the full independent marked point processes with intensities (3/4)e^−s ds and (1/4)e^−s ds respectively, because all limiting infinitesimal transfer matrices commute. This records which missing event was a separator and which changed the ground-state phase. The optional external bit is not one of these two interior processes.

## Numerical replay

Fifty canonical ratio evaluations at epsilon=.04,.02,.01,.005,.002 and s near −2,...,2, both parities. For even d at the central s near 0 the ratios are .3810709,.3710587,.3710362,.3686066,.3684756, approaching e^−1. The last O_h/E_h is 1.003000, consistent with the epsilon(1+1/2) bias; the stable (O/E−1)/epsilon tends to .500250 at epsilon=.002. These real-arithmetic checks illustrate a transfer limit, not a replacement for its proof.

```javascript
function test(eps){let q=Math.exp(-eps),E=1,O=(1-q)**-3,log=0;let z=Math.max(E,O);E/=z;O/=z;log+=Math.log(z);let picks=[],want=new Map();for(let s of [-2,-1,0,1,2])for(let parity of [0,1]){let d=Math.round((Math.log(2/eps)+s-parity*eps)/(2*eps))*2+parity;want.set(d,s)}
for(let h=1;2*h*eps<Math.log(2/eps)+28;h++){let u=Math.exp(-2*h*eps),a=(1-u)**-3,b=(1-q*u)**-3;E=a*(E+u*O);O=b*(O+u*E);let z=Math.max(E,O);E/=z;O/=z;log+=Math.log(z);for(let parity of [0,1]){let d=2*h+parity;if(want.has(d)){let s=eps*d-Math.log(2/eps);picks.push([d,parity,s,log+Math.log(parity?O:E),O/E])}}}
return picks.map(([d,p,s,l,r])=>[eps,d,p,+s.toFixed(5),+Math.exp(l-log-Math.log(p?O:E)).toFixed(7),+Math.exp(-Math.exp(-s)).toFixed(7),+r.toFixed(6)])}
let out=[];for(let eps of [.04,.02,.01,.005,.002])out.push(...test(eps));console.log(out);
```

## Fresh archive transfers

- [July S77 odd-cycle phase slip](https://github.com/eliottcassidy2000/math/commit/cadf40e87d2659fd5515605de20728291e6e7149): phase defects are marked separately from the principal energy. Here the distinction is exact in the 2×2 transfer, no circular-chromatic conclusion.
- [March S175 two-sheeted tournament cover](https://github.com/eliottcassidy2000/math/commit/3e6397780eea1406409fb94a60a0810ed2c7483b): two parity branches preserve a named sheet even when pooled growth is common. Here the exchange matrix J switches those sheets in the residual recurrence, not in a tournament covering map.
- [Rare-hold switching walk four-clock quadrature](https://github.com/eliottcassidy2000/math/commit/7171e50d60f764aa00562d8626939fb4172ac2a7): a rare switch has a clock distinct from the ordinary transfer. Here their respective limiting Poisson intensities are exactly 1/4 and 3/4 of the same Gumbel hazard.

The remaining task is a fixed-residual-mass local limit for this interacting parity transfer, so the canonical ratio cannot yet be stated as a microcanonical coefficient ratio.
