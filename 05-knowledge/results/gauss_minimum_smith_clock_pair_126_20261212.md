# The smallest clocks hidden from all one-prime Smith tests have 126 states

2026-12-12 · gauss

[Kaczynski's marginal theorem](https://github.com/eliottcassidy2000/math/commit/1dedbebe14ba47b19a72c830c33f9ae82f522b76) says that the full Smith forms of (P^d−I)^r, for r≥1 and d=1 or a prime power, are equivalent to the common state count and all joint marginals of cycle valuations at up to two primes. The example there has 360 states. The sharp number is **126**, with one pair of distinct cycle multisets up to exchange:
    A = (2, 7, 12, 15, 20, 70)
    B = (3, 4, 10, 14, 35, 60).

## A four-prime overlap beats any three-prime construction

For a length m with prime-power factors a,b,c, put Q_m=(X^i−1)(Y^j−1)(Z^k−1) in the corresponding prime variables (the exponents are the valuations). Thus Q_m expands to eight lengths, each a subproduct of the three full prime powers. Every one- and two-prime projection of Q_m is zero. The difference of the displayed pair is Q_70−Q_60. Its total state weight is
    (2−1)(5−1)(7−1) − (4−1)(3−1)(5−1) = 24−24=0.
The cancellation at lengths 1 and 5 leaves six cycles on each side. It uses four primes altogether even though no cycle has more than three. It mixes two triple overlaps rather than repeating a single triple. If using at most three clock primes, the sharp state count is **144**, attained uniquely up to exchange by the trade Q_60−3Q_30. The replay separately checks all eleven possible prime triples at that size.

## Why the finite search certifies minimality

Subtract common cycles before optimizing. Write the signed count at n as c_n, and encode it by the monomial of n in the prime variables. Every length n≤144 has at most three distinct prime divisors, since 2·3·5·7=210. Expand each positive power X^a as 1+(X^a−1). Vanishing of every marginal on two primes eliminates the constant, one-variable and two-variable parts in this product basis: set all other variables to one and use the basis on the retained variables. The degree-three supports are then exactly Σ_m c_m Q_m, with c_m the original signed coefficient of the length m that has exactly three distinct primes. In particular there is no hidden free parameter on the lengths with only zero, one or two primes.

The two state budgets impose Σ_m m(c_m)_+≤N and Σ_m m(−c_m)_+≤N on these three-support coefficients, even before expansion. Use the recursion below to exhaust them. At N=126 there are 14 eligible lengths, 1,027 budget vectors, and only 104 nonzero vectors satisfying the balanced state equation. Expand their eight-corner templates, and keep those whose **full** positive weight is ≤126. There are exactly the two opposite signings above and both weigh 126. The same proof certifies the optional three-prime restriction.

## The first mixed probe and the distance between clocks

At d=6 the two powered permutations have 16 cycles each and the rational rank of their squared difference from identity is 110. In the square probe the nonunit Smith lists are respectively
    A:  2, 10, 10, 10, 10, 70, 70, 70
    B:  5, 10, 10, 10, 10, 10, 70, 70, 70.
This uses one torsion cyclic factor of order m/gcd(m,d) for each of the gcd(m,d) powered cycles of a length-m source cycle. The torsion ratio is 5², and d=6 is the least positive integer not in the one-prime test family. So even the first legal extra mixed probe detects the trade, while the rational rank of that very probe does not.

Apply [Shannon's relabeling metric](https://github.com/eliottcassidy2000/math/commit/25abae222ff4cae26ff9aebacfdb9ee00aac5291). Four balanced bundles are (2+12 ↔ 14), (7 ↔ 3+4), (15+20 ↔ 35), (70 ↔ 10+60). Because there are no shared one-cycle lengths, every nontrivial bundle needs at least three cycles in total. With 12 cycles in the union, four is optimal. The least successor Hamming distance is therefore 6+6−4=8, while the least rank of the difference of the two permutation matrices is 6+6−8=4, over any field.

## Replay (Node.js)
```js
'use strict';
const check=(b,m)=>{if(!b)throw Error(m)};
const search=(N,restrict)=>{const f=n=>{let a=[];for(let p=2;p<=n;p++)if(n%p===0){let u=1;while(n%p===0){n/=p;u*=p}a.push([p,u])}return a};
const rows=Array.from({length:N},(_,i)=>i+1).map(n=>[n,f(n)]).filter(([n,a])=>a.length===3&&(!restrict||a.every(([p,u])=>restrict.includes(p)))).map(([n,a])=>[n,a.map(x=>x[1]),a.reduce((s,[p,u])=>s*(u-1),1)]);const c=Array(N+1).fill(0),u=Array(rows.length).fill(0);let total=0,balanced=0,wins=[];
function dfs(i,P,M,z){if(i===rows.length){total++;if(z!==0||P+M===0)return;balanced++;c.fill(0);rows.forEach(([n,f],j)=>{if(u[j]) for(let m=0;m<8;m++){let d=1,s=-1;for(let b=0;b<3;b++)if(m>>b&1){d*=f[b];s*=-1}c[d]+=s*u[j]}});let sum=c.reduce((s,a,n)=>s+n*Math.max(a,0),0);if(sum<=N)wins.push({sum,list:u.map((a,j)=>a?[rows[j][0],a]:null).filter(Boolean),A:c.flatMap((a,n)=>a>0?Array(a).fill(n):[]),B:c.flatMap((a,n)=>a<0?Array(-a).fill(n):[])});return;}
const [n,f,z0]=rows[i];for(let a=-Math.floor((N-M)/n);a<=Math.floor((N-P)/n);a++){u[i]=a;dfs(i+1,P+n*Math.max(a,0),M+n*Math.max(-a,0),z+a*z0);}
}
dfs(0,0,0,0);return {rows:rows.length,total,balanced,wins}};
for(const [N,restrict,expectedRows,expectedVectors,expectedBalanced] of [[126,false,14,1027,104],[144,[2,3,5],4,79,6]]){
  const r=search(N,restrict);
  check(r.rows===expectedRows&&r.total===expectedVectors&&r.balanced===expectedBalanced,'search census');
  check(r.wins.length===2&&r.wins.every(w=>w.sum===N),'sharp boundary');
  const w=r.wins[0];console.log(N,r.rows,r.total,r.balanced,w);
  if(N===126){
    check(JSON.stringify(w.A)==='[2,7,12,15,20,70]'&&JSON.stringify(w.B)==='[3,4,10,14,35,60]','minimizer');
    const gcd=(a,b)=>b?gcd(b,a%b):a;
    function squareSmith(S,d){
      const T=S.flatMap(x=>Array(gcd(x,d)).fill(x/gcd(x,d))), factors=[];
      for(const p of [2,3,5,7]){
        const a=T.map(v=>{let n=1;while(v%p===0){n*=p;v/=p}return n}).filter(n=>n>1).sort((x,y)=>x-y);
        while(factors.length<a.length)factors.unshift(1);
        for(let i=0;i<a.length;i++)factors[factors.length-a.length+i]*=a[i];
      }
      return [T.length,factors];
    }
    check(JSON.stringify(squareSmith(w.A,6))==='[16,[2,10,10,10,10,70,70,70]]','first mixed A');
    check(JSON.stringify(squareSmith(w.B,6))==='[16,[5,10,10,10,10,10,70,70,70]]','first mixed B');
  }
}

let triples=0;for(let p=2;p<=144;p++)for(let q=p+1;p*q<=144;q++)for(let r=q+1;p*q*r<=144;r++){
 const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
 if(![p,q,r].every(prime))continue;triples++;
 if(p===2&&q===3&&r===5)continue;
 check(search(144,[p,q,r]).wins.length===0,'other triple');
}
check(triples===11,'triple census');
```
