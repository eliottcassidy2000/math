# Erdős #25 with one-sided compatible gcd marks

The [compatible gcd diversity theorem](https://github.com/eliottcassidy2000/math/commit/02e77981f87c4c84de3165a8813426a22503ec6b) bounds the number of different overlap divisors incident at every rule. In the second moment, it is enough for just **one end of every compatible pair** to own its gcd. The other end only contributes to a single progression count on that face. This allows some rows to have unbounded incident diversity, even after every reciprocal-summable removal.

Let C_i=[a_i] mod m_i have distinct moduli and finite delays T_i>=m_i. For each i assign nonnegative weights theta_(i,d) to divisors d of m_i, with sum_d theta_(i,d)<=B uniformly. Require that for each compatible distinct pair i,j with g=gcd(m_i,m_j),
```
theta_(i,g)+theta_(j,g) >= 1.
```
In particular it suffices to orient compatible pairs so each row pays for at most B distinct **outgoing** gcds. Then the activated union has logarithmic density equal to its unactivated profinite Haar mass. If the physical modulus set has natural density zero, it also has natural density with that value. This is a restricted theorem for [Erdős #25](https://www.erdosproblems.com/25), not a proof for arbitrary phases and overlaps.

## Prefix quotient preserves the budget

Fix a finite prefix, let P be its lcm, and work on a class z mod P accepted by that prefix. Restrict other rules to this class and read n=z+Pu. A compatible rule of old modulus m_i becomes one cylinder of modulus q_i=m_i/gcd(m_i,P). For any compatible pair in the new coordinate, its original pair was compatible and the quotient gcd is g'=g/gcd(g,P). At each row transfer its weights to quotient divisors and use the **maximum** when several original divisors map to the same one. The total at each row cannot increase; the actual original gcd guarantees the pair condition in the quotient. This applies even if distinct original rules become equal quotient cylinders.

## Single-owner second moment

For each activated hit of the tail up to X on that class, choose one witness row, so assigned integer sets are disjoint. Let c_i be P/H_X times its harmonic mass. Put alpha=sum_i c_i and Z=sum_i q_i c_i 1_{C_i'} on the quotient Haar space, with C_i' the quotient cylinder. Then EZ=alpha, and with beta the measure of the quotient union, alpha²<=beta E Z².

For a quotient face A=[a] mod d let S_A be the sum of c_j over **all** active witness rows whose quotient cylinder is contained in A, and M_A the same sum with each row multiplied by its weight theta_(j,d). Count a weight once for its own face. All hit integers entering S_A are distinct, are in one original progression of step P d, and are at least d by activation. The harmonic sum of distinct such integers through X is at most 1/d+H_X/(P d), so d S_A<=1+P/H_X=:L_X. The same inequality applies to the literal self-face of a row, hence q_i c_i<=L_X.

On expanding E Z², the diagonal is <=L_X alpha. A compatible distinct pair contributes twice d c_i c_j for its gcd face. The pair condition pays that contribution in 2 d M_A S_A: the coefficient there is 2 d c_i c_j times the sum of the two ownership weights. Extra cross terms are nonnegative. Hence
```
alpha² <= beta [L_X alpha + 2 Σ_A d M_A S_A]
       <= beta L_X (1+2B) alpha.
```
The second inequality only sums **owner** loads, since Σ_A M_A<=B alpha. Thus the tail's actual upper logarithmic density on all accepted classes together is at most (1+2B) times its Haar mass outside the prefix, taking X to infinity at fixed P. That Haar mass tends to zero as the prefix grows. The actual delayed prefix differs from the unactivated periodic prefix only finitely, and gives the reverse bound.

For natural density under N(X)=#{m_i<=X}=o(X), take rho_X increasing to infinity with rho_X N(X)/X->0. First discard rows m_i>X/rho_X: each has at most X/m_i activated hits because T_i>=m_i, so these rows cost o(X). Use c_i=P/X times assigned counts for the others. The count in a face of step P d is <=X/(P d)+1, and d<=X/rho_X for all relevant faces. Thus L_X is now 1+P/rho_X. The same finite-prefix sandwich works as before. No uniform estimate on a growing prefix modulus is needed.

## The oriented condition is strictly broader

For each j pick j fresh odd primes p_(j,s) and let D_j be their product, with all such primes distinct. Reserve disjoint private odd-prime pools, each of divergent reciprocal sum, for every hub and leaf family. For group j use hub moduli 2D_j l over its hub pool, and leaf moduli 2p_(j,s)q over the pool for leaf family s. For the strictness example take all residues zero, so all pairs are compatible. A hub sees every one of the j gcds 2p_(j,s); these are all distinct. Orient each same-group hub/leaf pair from the leaf to the hub and orient every other pair arbitrarily. A hub pays only gcds 2 and 2D_j, and a leaf only 2 and 2p_(j,s). This gives B<=2. Each family has divergent reciprocal modulus sum, so removing any reciprocal-summable set leaves members of every family and unbounded incident diversity remains. Private pools exist by the divergent sum of prime reciprocals, growing a finite block for each scheduled pool in turn.

If the core primes are taken with summable reciprocal sum, the physical modulus board is sparse as well: a fixed finite collection of groups is a finite union of scaled prime sets, while the remaining union is contained in multiples of its core primes, whose upper counting density is bounded by their reciprocal tail. All moduli are even and the zero-residue example has Haar survivor mass at least one half. This illustrates strictness of the overlap criterion, not exclusive applicability or a resolution of the full problem.

## Finite role and quotient checks

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function prime(a){for(let j=2;j*j<=a;j++)if(a%j===0)return false;return a>1}
let q=2;function next(){do q++;while(!prime(q));return q}
let groups=[];
for(let j=1;j<=8;j++){
 const p=Array.from({length:j},()=>BigInt(next()));
 const ds=p.reduce((x,y)=>x*y,1n);
 const hub=[next(),next(),next()].map(l=>2n*ds*BigInt(l));
 const leaves=p.flatMap(a=>[next(),next()].map(l=>2n*a*BigInt(l)));
 groups.push(hub.map(m=>[m,0,j]).concat(leaves.map(m=>[m,1,j])));
}
const a=groups.flat(), G=a.map(()=>new Set()),O=a.map(()=>new Set());let tests=0;
for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
 const [m,t,g]=a[i],[n,u,h]=a[j],d=gcd(m,n);
 G[i].add(d);G[j].add(d);
 const k=g===h&&t!==u?(t?i:j):i;
 O[k].add(d);
 for(const P of [1n,2n,30n,210n,2310n,30030n]){
   if(gcd(m/gcd(m,P),n/gcd(n,P))!==d/gcd(d,P))throw Error("projection");
   tests++;
 }
}
const outgoing=Math.max(...O.map(x=>x.size)),incident=Math.max(...G.map(x=>x.size));
if(outgoing>2||incident<8)throw Error("wrong separation");
console.log({rows:a.length,tests,outgoing,incident});
```
