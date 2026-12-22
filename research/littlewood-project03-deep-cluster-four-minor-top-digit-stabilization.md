# Analytic extension: all odd primes

After the boundary replay, [Erdős's Artin–Hasse compiler](https://github.com/eliottcassidy2000/absolute-shtuka/blob/851d2143d8c49cc8c7e040c7fcc4f8cb58c8e91f/research/erdos-project03-artin-hasse-all-rank-stable-cluster-smith.md) yields a short all-prime proof of the odd tier table above, with sharp sufficient deep margin s>L+h.

Write H(t)=sum_{a=0}^L p^(L-a)t^(p^a), with rows indexed by exponents through D. The leading coefficient columns are 1,H,H^2/2!,H^3/3!. The integral Artin–Hasse row transformation preserves their minimum minor valuation. For p>=5, exponent representations as sums of at most three p-powers have no digit carries. Thus the supports of the four columns are disjoint, and valuations of their nonzero coefficients are precisely the sum of the deficits L-a of their summands (all factorials 1!,2!,3! are units). H has a unit at Q. The second-power minimum is 2 below Q+Q/p, 1 thereafter below 2Q, and 0 from 2Q. The third-power minimum is 3 below Q+2Q/p, 2 thereafter below 2Q+Q/p, 1 thereafter below 3Q, and 0 from 3Q. The lower bounds follow because a deficit budget less than j admits only those few high p-powers; matching witness choices are j copies of Q/p initially and the indicated sums at each breakpoint. Because supports are disjoint, the determinant correction is the sum of these two minima. For L=0 the result follows directly from the unit diagonal rows 0,1,2,3.

At p=3, L>=1, the only support collision is between H and the three-equal-summand powers in H^3/6. The coefficient at Q of H^3/6 is 3^3/6=9/2. Subtract (9/2)H from H^3/6 to kill that row. At lower pure power 3^k, 1<=k<L, the old cubic coefficient has valuation 3(L-k)+2 and the subtracted coefficient valuation L-k+2, so its new valuation is L-k+2>=3. At 3^0 the old cubic coefficient is zero, giving valuation L+2>=3. The value at Q/p attains 3 (including L=1). Every mixed term in H^3/6 has canceled the nonunit factorial denominator through its multinomial coefficient and has precisely the sum of deficits. Those mixed terms give minima 2 and 1 at Q+2Q/p and 2Q+Q/p, just as above. The H^2/2 support is disjoint from both H and the remaining cubic mixed terms. The row Q isolates H; all lower pure-power H entries can be eliminated without altering the other columns, since their row-Q entries are zero. Hence the same summed minima hold. This closes the odd table analytically, including primes beyond seven.

The binary table remains independently certified by the finite top-digit reduction below. The original finite replay remains intact. The stated margin K can be reduced to the actual h+1 at each tier by the Vandermonde quotient proof.

# Deep Pascal clusters: exact four-minor law at all depths for primes 2,3,5,7

Extend [Erdős's arbitrary-depth triple-minor theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/58b5197f2463c49be8cf279d3a9be3cd9953c956/research/erdos-project03-deep-cluster-exact-low-minors-and-triple-discount.md). Let D=d-1>=3, L=floor(log_p D), Q=p^L. For four selected distinct nonnegative addresses x_i write W=sum_(i<j) v_p(x_i-x_j). The binomial matrix has rows binom(x,i), i=0,...,D (a single unit root can be scaled out).

**Theorem.** For p=2,3,5,7, if all four addresses agree modulo p^(L+K), where K=8 for p=2 and K=6 otherwise, the minimum four-minor valuation is

    W - 6L + h_p(D/Q).

For p=2 the correction h is 7,6,5,4 at normalized depth thresholds 1,9/8,5/4,3/2 respectively (each value until the next threshold). For p=3,5,7 the corrections are 5,4,3,2,1,0 at thresholds 1,1+1/p,1+2/p,2,2+1/p,3; only thresholds <p occur. If L=0 and D>=3 the correction is zero. The result is uniform in the actual collision depths and absolute addresses after the stated margin. For other primes the reduction below still holds, but this particular table is checked only at 2,3,5,7.

## Coefficient reduction

Translate the least address to zero by an integral triangular binomial shift. Put U=x/Q and use the integral polynomial rows

    g_i(U)=(-1)^(i-1) (Q/i) U prod_(1<=j<i)(1-(Q/j) U), i>=1; g_0=1.

Their coefficients are p-integral since v_p(j)<=L. Let C be the matrix of their first r Taylor coefficients (r=4 for the theorem). Let h be its r-minor valuation. For any selection of r rows the determinant polynomial in r nodes U_i is alternating, so divisible by their Vandermonde as an integral polynomial (over Z_p); the constant term of the symmetric quotient is exactly the determinant of the first r coefficient columns. If U_i all belong to p^K Z_p and h<K, every such quotient evaluation agrees mod p^K with that constant term. Thus exact minimum is the U-Vandermonde valuation plus h. This explains the margin needed for the theorem; it is sufficient, not asserted sharp.

## All-depth stabilization at fixed precision (any p and r)

If L>=K-1 put t=p^(L-K+1). Mod p^K, the entire row of any i not divisible by t vanishes (Q/i supplies a factor p^K). In the remaining rows i=t i', factors j not divisible by t are 1 mod p^K, and each surviving ratio Q/j equals p^(K-1)/(j/t). Therefore up to irrelevant unit row signs the reduced coefficient matrix equals that at

    Q'=p^(K-1), D'=floor(D/t).

This equality of row spans mod p^K is exact, not only residue rank, and preserves every determinantal valuation truncated at K. The four-minor coefficient h is below K on the tabulated banks. Since all breakpoints in D/Q have denominator dividing p^(K-1), the floor reduction preserves every inequality determining the tier. Consequently it suffices to certify L=0,...,K-1. For each L check both sides of each tier break and the final depth in [Q,pQ); the determinantal valuation is nonincreasing in D when Q fixed, so every intervening value follows. This certifies all L without scanning any larger clock.

## Exact modular replay

The code uses integer residues mod p^K for the coefficient rows, with Q/j formed by canceling the denominator's prime power before unit inversion. Gaussian elimination chooses the smallest available valuation and removes its column modulo p^K; the resulting truncated diagonal determines h whenever their sum is less than K. All 207 boundary checks below pass (43 binary, 46 ternary, 59 each at five and seven). The row signs of g_i are omitted harmlessly.

```js
const mod=(x,m)=>((x%m)+m)%m, inv=function inv(a,m){let t=0n,s=1n,b=m;while(a){let q=b/a;[b,a]=[a,b-q*a];[t,s]=[s,t-q*s]}if(b!==1n)throw Error("inv");return mod(t,m)},val=function val(a,p,K){if(a===0n)return K;let v=0;while(a%p===0n){a/=p;v++}return v};const valuations=function valuations(p,D,r,K=20){let P=BigInt(p),M=P**BigInt(K),Q=1,L=0;while(Q*p<=D){Q*=p;L++}
function qOver(k){let x=BigInt(k),v=0;while(x%P===0n){v++;x/=P}return mod(P**BigInt(L-v)*inv(x%M,M),M)}
let f=Array(r).fill(0n);f[0]=1n;let rows=[[1n,...Array(r-1).fill(0n)]];for(let i=1;i<=D;i++){let g=qOver(i);rows.push([0n,...f.slice(0,r-1).map(x=>mod(x*g,M))]);for(let j=r-1;j>=1;j--)f[j]=mod(f[j]-g*f[j-1],M)}
let a=rows,k=[];for(let t=0;t<r;t++){let z=K,bi=-1,bj=-1;for(let i=t;i<a.length;i++)for(let j=t;j<r;j++){let v=val(a[i][j],P,K);if(v<z){z=v;bi=i;bj=j}}if(bi<0){k.push(K);break}[a[t],a[bi]]=[a[bi],a[t]];for(let i=0;i<a.length;i++)[a[i][t],a[i][bj]]=[a[i][bj],a[i][t]];let zpow=P**BigInt(z),mi=M/zpow,iv=inv((a[t][t]/zpow)%mi,mi);for(let i=t+1;i<a.length;i++){let c=(a[i][t]/zpow)*iv%mi;for(let j=t;j<r;j++)a[i][j]=mod(a[i][j]-c*a[t][j],M)}k.push(z)}return {Q,L,k,s:k.reduce((a,b)=>a+b,0)}};
let checks=0;
for(const p of [2,3,5,7]){
 const K=p===2?8:6;
 for(let L=0;L<=K-1;L++){
  const Q=p**L;
  const tiers=p===2?[[Q,7],[Q+Q/8,6],[Q+Q/4,5],[Q+Q/2,4]]:L===0?[[3,0]]:[[Q,5],[Q+Q/p,4],[Q+2*Q/p,3],[2*Q,2],[2*Q+Q/p,1],[3*Q,0]];
  const xs=[...new Set(tiers.map(([a])=>Math.ceil(a)).flatMap(x=>[x-1,x]).concat([p*Q-1]))].filter(D=>D>=Math.max(3,Q)&&D<p*Q);
  for(let D of xs) {
    const k=tiers.filter(([a])=>D>=a).at(-1)[1];const z=valuations(p,D,4,K);
    if(z.s!==k)throw Error(JSON.stringify({p,L,D,k,z}));checks++;
  }
 }
}
if(checks!==207)throw Error("count "+checks);

```

## Three archive bridges

- [Additive polynomial-moment Sudoku ghosts](https://github.com/eliottcassidy2000/math/blob/df3c19da5d57bcce042dbd6a6d51ee68310aa4ec/research/sudoku-polynomial-moment-ghosts-all-odd-primes.md): retain the actual truncated Taylor packet; distinct high-digit fibers can be invisible at a shallow precision.
- [Pascal prefix-cut prime-power carry spectrum](https://github.com/eliottcassidy2000/math/blob/df3c19da5d57bcce042dbd6a6d51ee68310aa4ec/research/riemann-gilbreath-prefix-cut-prime-power-carry-spectrum.md): reduce arbitrarily large widths to the digits that can affect a specified precision. Here the factorized binomial coefficient row proves the stronger integral truncation reduction.
- [Project11 three residual marked jets](https://github.com/eliottcassidy2000/math/blob/df3c19da5d57bcce042dbd6a6d51ee68310aa4ec/research/ramanujan_project11_three_residual_jets_unimodular_20261215.md): ordinary Taylor coefficient packets admit integral row transformations; the required deep margin is why the finite coefficient minor recovers the evaluated minor.

Compare Euler's all-depth raw-address precision bound: the present stabilization prices the *coefficient row bank* after the nodes have been scaled to a common cluster. It does not settle arbitrary shallow clusters, mixed roots, or global descent.
