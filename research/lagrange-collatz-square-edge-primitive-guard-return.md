# Square-edge Pell seeds return to their literal guards after 4 and 24 unit steps

The [raw square-edge Pell families](https://github.com/eliottcassidy2000/math/commit/3dfda744db4f60b41652bf9456c68fbe9fd6737c) used huge powers returning the *entire* norm state modulo 2Ps. The actual physical guards are much cheaper. On the two specified positive unit orbits, the guard-preserving exponents are **exactly the multiples of 4 (distance 4)** and **exactly the multiples of 24 (distance 5)**. This is a classification on those unit orbits, not a census of all norm solutions or all raw edges.

Use the preceding notation U=Pn, V=sm, D=PQ/s² and `(U,V)↦(uU+DvV,vU+uV)`. Put R0=2P=A·2^(K+k+1), where k is the last guard. Exact physical acceptance is
```
P|U, s|V,         (V/s)² ≡ m_0² mod R0.
```
Indeed x_1=(3m²+1)/A; integrality and the required residue x_1 mod 2^(K+k+1) are jointly equivalent to the displayed square congruence since gcd(3,A)=1. At that precision the entire shortcut parity word describing the intervening odd returns and the final odd quotient is fixed. This gives necessity as well as sufficiency (the odd return parity cylinder is unique). The congruence forces m even. The norm equality guarantees the last endpoint square once the guards are fixed. On the positive forward unit branch m and n stay positive whenever integral, and the initial source is positive.

All conditions can be tested modulo M=sR0. At q=p^a exactly dividing M let s_q=gcd(s,q), P_q=gcd(P,q), and q'=q/s_q. Check U mod P_q, V mod s_q, and use V/s_q·(s/s_q)^(-1) mod q' to read m at the remaining precision. The factorization M=2048·9·7·37 (distance 4) or M=65536·9·67 (distance 5) gives these complete orbit checks:
```
distance   q        seed-vector period   accepted exponents in that period
4          2048     32                   0 mod 4
4          9         2                   all
4          7         2                   all
4          37        1                   all
5          65536   256                   0 mod 8
5          9         3                   0 mod 3
5          67        2                   all
```
The seed residue repeats, making the tests valid for every exponent. Combined, the distance-four timer is purely dyadic, while distance five also needs a genuinely odd period-three guard. The first new starts in these two branches have 61 and 200 decimal digits; the first is 2673058765718352222091934708349560283778283786775258714921557. Their asymptotic start counts up to X, within the respective forward unit orbits, are (log X)/(2δ log(u+v√D))+O(1), with δ=4 or 24, since m grows geometrically and x_0 is asymptotically proportional to m². The earlier all-state returns 795648 and 9879552 were sufficient but not sharp for this task.

Exact replay for every local order (298 vector steps total):
```js
const cases=[
  [9842n,2364893n,23838n,33152n,72n,3286n,708n,[[2048n,32,4],[9n,2,1],[7n,2,1],[37n,1,1]]],
  [1407n,3751n,100n,68608n,288n,8397286n,1322220n,[[65536n,256,8],[9n,3,3],[67n,2,1]]]
];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function inv(a,m){for(let x=1n;x<m;x++)if(a*x%m===1n)return x;throw Error("inv");}
for(const [D,u,v,P,s,m,n,rows] of cases)for(const [q,period,step] of rows){
  const ss=gcd(s,q), pp=gcd(P,q), Q=q/ss, i=Q===1n?0n:inv(s/ss,Q);
  const a=P*n%q,b=s*m%q;let x=a,y=b;
  for(let j=1;j<=period;j++){
    [x,y]=[(u*x+D*v*y)%q,(v*x+u*y)%q];
    const z=y/ss*i%Q, ok=x%pp===0n&&y%ss===0n&&(z*z-m*m)%Q===0n;
    if(ok!==(j%step===0)||(x===a&&y===b)!==(j===period))throw Error("local check");
  }
}
```

Peer bridge: [the mixed 2/3-adic reachability construction](https://github.com/eliottcassidy2000/each-problem/commit/1f2da68956c0d5e14ec986c2c7f1226d2f22849d) likewise preserves both local shores, but in a different object. Here the ternary part is a guard for a known exact Pell point, not a CRT claim about solving its norm. Three archive reads: [S296's multi-core ready return](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session296_multicore_metagraph_20261113/README.md#L7-L25) retains a named physical port rather than a full graph reset; [S297's marked cyclic origin](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session297_parity_cutoff_20261113/README.md#L7-L25) distinguishes exact witnesses from congruence density; [S298's neutral root preparation](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session298_exact_target_geometry_20261113/README.md#L7-L25) also uses a reduced marked return period rather than preserving all coordinates.

Plasma resumed [polynomial samples L1283–1341](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L1283-L1341): retain histories at cuts and couple rounded and unrounded copies when removing grids. Random [inverse duration L460–493](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_duration.tex#L460-L493) uses a two-step rational cycle and a tight state sequence in a different inverse problem. Neither yields an infinite trail of raw marks on one ordinary orbit.
