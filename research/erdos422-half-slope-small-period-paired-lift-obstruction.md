# Erdős #422: paired address lifts exclude every half-slope period through twelve

Use the legal Hofstadter Q recurrence Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)). For the ordinary initial conditions the problem is whether infinitely many values are never hit. This note excludes a concrete finite family of asymptotic models without using any initial condition, then gives a general power-law escape test. Neither proves infinite omission or global legality. The result is below the scope of [Fox's nonconstant-slope quasilinear examples](https://math.colgate.edu/~integers/q68/q68.pdf), which do not have the common slope 1/2 and can use different initial conditions and conventions.

## Half-slope periods with paired addresses

If R(n)=2Q(n)-n is eventually periodic, its period p is even because R(n)=n mod 2. Define the two parents
```
a=(n+1-R(n-1))/2,   b=(n+2-R(n-2))/2.
```
They are large for large n in the periodic model, and the recurrence becomes
```
2R(n)+R(n-1)+R(n-2) = 3+2R(a)+2R(b).
```
At n+p the parents are a+p/2 and b+p/2, but the entire left side is unchanged. Therefore the sum of the two parent deviations itself is invariant under the joint half-period shift. Reading just the two recurrence rows mod 2p does not carry all of that information: it tests their difference only after multiplication by 2. Keep the marked sum mod 2p as a separate condition. Equivalently, if D(i)=R(i+p/2)-R(i), the named parents must satisfy D(a)+D(b)=0 before reducing. This is the same signed-component law as a bipartite seam, not an assertion that the graph of parent addresses is always bipartite.

The recurrence residues r_i=R(i) mod 2p determine both parents modulo p. Enumerate the p choices for each r_i of the correct parity. For each row whose addresses are already known impose both recurrence residues mod 2p and the stronger direct sum equality mod 2p. The exact replay has *zero* leaves for p=2,4,6,8,10,12. For comparison, imposing just the two recurrence residues leaves possibilities for all the small periods (for example 384 at p=8 and 1184 at p=10). For any legal tail this is therefore a deterministic obstruction, not a claim about the stability of finite numerical simulations.

```js
function check(p){
  const m=2*p,h=p/2,r=Array(p).fill(-1),stats=Array(p+1).fill(0);
  const mod=(x,k)=>(x%k+k)%k;
  const rows=Array.from({length:p},(_,i)=>[i,(i+p-1)%p,(i+p-2)%p]);
  function ok(){
    for(const [i,j,k] of rows){
      if(r[j]<0||r[k]<0)continue;
      const a=mod((i+1-r[j])/2,p),b=mod((i+2-r[k])/2,p);
      const aa=(a+h)%p,bb=(b+h)%p;
      if(r[a]>=0&&r[b]>=0&&r[aa]>=0&&r[bb]>=0&&mod(r[a]+r[b]-r[aa]-r[bb],m))return false;
      if(r[i]<0)continue;
      if(r[a]>=0&&r[b]>=0&&mod(3-2*r[i]-r[j]-r[k]+2*r[a]+2*r[b],m))return false;
      if(r[aa]>=0&&r[bb]>=0&&mod(3-2*r[i]-r[j]-r[k]+2*r[aa]+2*r[bb],m))return false;
    }
    return true;
  }
  function dfs(i){
    stats[i]++;
    if(i===p)return;
    for(let u=i%2;u<m;u+=2){r[i]=u;if(ok())dfs(i+1);}
    r[i]=-1;
  }
  dfs(0);return stats;
}
for(const p of [2,4,6,8,10,12]){
  const x=check(p);
  if(x[p]!==0)throw Error("surviving modular chart");
  console.log(p,x);
}
```

## A power-law escape test at any scale

If an infinite legal sequence eventually obeys Q(j)<=b j for some b in (0,1), then
```
Q(n) >= c n^gamma,     gamma = log(2)/log(1/(1-b)),
```
for some c>0. Indeed both parent addresses at sufficiently large n are at least (1-b)n. Choose c small enough on the initial finite interval, and use induction: their two contributions give at least 2 c ((1-b)n)^gamma = c n^gamma. Thus a bounded recurring value forces limsup Q(n)/n=1, since legality of the next row gives Q(n)<=n. Also b<1/2 is impossible as an eventual upper slope, because the same formula would give gamma>1. If Q(n)/n has a limit b, then b=1 cannot hold (both parent addresses would be o(n), and Q at each parent is at most its index); b=0 is excluded by the upper slope 1/4 or by the preceding argument; for 0<b<1 both parents are asymptotic to (1-b)n, so b=2b(1-b), which forces b=1/2. The chart test shows that this particular limit, if it holds, still cannot be modeled by a short exact periodic deviation.

The escape test concerns growth, not coverage of values. Compare [Gauss's near-diagonal crash ledger](https://github.com/eliottcassidy2000/math/commit/c5517f8fba75906b9b3c703295877630282b379e) for first returns to a fixed low band, and [first-crossing hole budgets](https://github.com/eliottcassidy2000/math/blob/09e325a43675a9801aa3404e54a3ee9e80b09ff6/research/gauss-erdos422-first-crossing-permanent-hole-budget.md) for quantitative sufficient conditions for actual omissions. This uses the archive's [signed Pell valuation graph](https://github.com/eliottcassidy2000/math/blob/8ef5d0c84e158dac4a51ad0f5d130f4a3256107b/research/erdos367-935-pell-exact-valuation-signed-graph.md) only as the idea of keeping a paired-address equation before contracting its signed components; the recurrence equality above is proved directly.
