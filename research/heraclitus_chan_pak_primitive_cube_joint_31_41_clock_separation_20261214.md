# Two silent projections and a live mixed clock on the primitive Hamilton cube

The [primitive 101-adic tournament cube](https://github.com/eliottcassidy2000/math/blob/be48bd6e0e2558ea76708dbf39f5a5cd462e7cf0/research/chanpak_primitive_physical_cube_101_adic_cantor_selector_20261214.md) has actual strong tournaments, literal arc flips, and ordinary Hamilton-path counts without the old universal 3-factor. Its normalization denominator Q−h=1271=31*41 selects two singular clocks. The two individual projections are identically silent from depths 17 and 23 respectively, but their joint clock stays nonzero even modulo either prime until depth **761**. The extension to all prime powers gives an exact separation, not just an example.

## Singular lifts on the primitive cube

For a k-block cube write n=k−i for a nonterminal switch, h=101, Q=1372, R=Q/h. Divide the increment by the unit h^(k−2) at 31 and 41. The result is
```
F(n)=661+1623*(1+R+...+R^(n−1)).
```
Both primes divide Q−h, so F(n)≡661+1623n modulo either prime. The roots are 16 mod 31 and 22 mod 41; the terminal charge 6h^(k−1) remains a unit. The same geometric-sum calculation as for the [singular 67-clock](https://github.com/eliottcassidy2000/math/blob/08a51bb0e46a1d96f407d302c7b1317c303f93bc/research/heraclitus_chan_pak_singular_sixty_seven_clock_and_first_zero_factor_20261214.md) gives F(n+p^j)−F(n)≡1623*p^j mod p^(j+1). Since 1623 is a unit at both primes, the roots lift uniquely along 31^a and 41^b. The first three exponents are 16,109,12602 on the 31 side, and 22,1416,13183 on the 41 side.

## No premature mixed-clock disappearance

Let p,q be 31 and 41 in either order and consider p^a*q^b. The first physical zero factor is at k=n_*+1, where n_* is the positive CRT solution of F(n)≡0 modulo both powers. This yields exact integer silence. We show that before then the histogram is not even coefficientwise zero modulo p^a (and symmetrically q^b).

Take the component where the q-coordinate has primitive q^b-th root of unity. The [mixed-clock charge rule](https://github.com/eliottcassidy2000/math/blob/873663a9e990e2786a8f242c447d224f25cedd0d/research/gilbreath_cyclic_apex_trade_all_prime_power_digits_and_support_20261214.md) applies: factors with q^b not dividing the increment are units in this component; only the q^b-divisible switches contribute to its p-content. Write qualifying exponents as n=n_q+j*q^b with j≥0, where n_q is the least positive q-root. The first CRT root has j=j_* in [0,p^a−1]. By nested p-roots, among j=0,...,j_*−1 the number with p-order at least l is floor(j_*/p^l). Thus, writing u=p^(a−1), phi=(p−1)u, the total charged weight before n_* is at most
```
j_* + sum_(1≤l<a)(p^l−p^(l−1))*floor(j_*/p^l) ≤ a*phi.
```
If none are charged the component is a unit. Otherwise the content exponent is max(0,floor((S−u)/phi))≤a−1. It follows that the full histogram cannot vanish coefficientwise modulo p^a before the first common CRT root. Swapping p,q proves the same for q^b. The analogous one-prime argument is obtained by using the full interval of exponents. In particular the pure clocks are already silent for depths 23 through 760 while the mixed histogram still sees a digit.

The exact first silent depth is as follows (rows exponent of 31, columns exponent of 41):
```
       1         2          3
1      761       29994      82105
2      2032      238438     47086227
3      1144661   39009022   1040582442
```

This is a joint-residue phenomenon for ordinary physical counts, not a claim of arbitrary count coverage, of a new dimension limit, or of prime-wall behavior.

## Exact replay

```js
const h=101n,Q=1372n,D=Q-h, mod=(x,q)=>(x%q+q)%q;
function inv(x,q){let a=mod(x,q),b=q,s=1n,t=0n;while(b){const k=a/b;[a,b]=[b,a-k*b];[s,t]=[t,s-k*t]}if(a!==1n)throw Error('inverse');return mod(s,q)}
function pw(a,b,q){let c=1n;for(;b;b>>=1n,a=a*a%q)if(b&1n)c=c*a%q;return c}
function F(n,q){const T=D*q,a=pw(Q*inv(h,T)%T,n,T)-1n;if(a%D)throw Error('predivision');return mod(661n+1623n*h*(a/D),q)}
function roots(p){let n=0n,B=1n;const out=[];for(let e=1;e<=3;e++){
 const v=[];for(let j=0n;j<p;j++)if(F(n+j*B,B*p)===0n)v.push(n+j*B);
 if(v.length!==1)throw Error('root');n=v[0];B*=p;out.push([n,B]);}return out}
const P=roots(31n),R=roots(41n);
const expected=[[761n,29994n,82105n],[2032n,238438n,47086227n],[1144661n,39009022n,1040582442n]];
for(const [i,[x,p]] of P.entries())for(const [j,[y,q]] of R.entries()){
 const n=x+p*mod((y-x)*inv(p,q),q);
 if(n+1n!==expected[i][j]||F(n,p*q)!==0n)throw Error('CRT');
}
console.log(expected.map(row=>row.map(String)));

```
