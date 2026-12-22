# Product shores: exact all-budget online/offline separation

2026-12-22. Littlewood's [two-deletion matching boundary](https://github.com/eliottcassidy2000/math/blob/e54772c327c12837b5941def3aa1d9311c6774f8/research/littlewood-two-vertex-deletion-matching-boundary-all-size-fault-law.md) shows a lost final matching can cost one extra read. In a complementary Cartesian geometry, generalize [Riemann's two-shore pair separation](https://github.com/eliottcassidy2000/math/blob/7e2dfdf3624c8374cd170c54944b4f1d3280c9a1/research/riemann-jordan-online-offline-multicover-two-shore-separation.md) to ALL numbers of shores, local subset sizes, cover demands and erasures. The separation is unbounded even multiplicatively.

## Exact formulas

Take s>=1 shores of k>=r>=1 named readers each. A register is a Cartesian tuple of one r-subset from each shore and is read by its sr named elements. Thus there are binom(k,r)^s registers, each of degree sr. Let h=k-r, q>=1 and 0<=e<=sr-q. If a_i readers have succeeded on shore i, minimum coverage over all registers is

    sum_i max(0,a_i-h).

This is exact because the r-subsets can be chosen independently to minimize their intersection with each chosen set. Let G_q(e) count worst-case successful reads in the live cover game, and K_q(e) be worst minimum q-cover after static deletion of up to e names. Write e=As+B, 0<=B<s. Then

    G_q(e)=q+h ceil((q+e)/r),
    K_q(e)=q+h m,
    m=min{j>=1: j(r-A)-max(0,j-(s-B)) >= q}.

### Proof: live cost

Upper: concentrate on one shore at a time, exhausting its available names unless the q-cover finishes sooner. Each used shore costs at most h plus its contribution to the target. Exactly q contributions are collected overall, since a successful read raises coverage by at most one. If m_live=ceil((q+e)/r) shores have been exhausted, their coverage is at least m_live r-e>=q; more shores can never be needed. Thus total successes at most q+h m_live.

Lower: give every shore its initial h successful names for free of erasure; once a shore has h successes, erase any subsequent attempted name on that shore while any budget remains. The first positive contribution cannot arrive until all e erasures are spent. Let J be the shores with at least h successes by the finish (when h=0 count only attempted shores). All erasures occur on these shores; each has at most r-f_i successful demand contributions, where f_i is the number of its erased names. In this adversary f_i<=r because the first h names all succeeded. Hence q<=J r-e. Every such shore costs h successes before any contribution, giving at least q+h ceil((q+e)/r). The formula also covers h=0, which simply counts q successes. No adaptivity or interleaving can avoid the initial costs.

### Proof: offline cost

For a static deletion vector f_i, the available demand capacity is c_i=max(0,r-f_i). The minimum cover costs q+h*j, where j is the number of activated shores: take the j largest capacities with sum at least q; acquire those contributions and pay h on each. Any competing cover activates at least j shores, so cannot improve. Worst deletion is attained by distributing e as evenly as possible. To see this, transfer one erased name from a shore with f_i>=f_j+2 to shore j. If both f_i,f_j<r this balances their capacities, decreasing or preserving every sum of largest j capacities. If f_i>r and f_j<r, the transfer only lowers a capacity. If both >=r, nothing changes. At f_i=r the same balancing argument applies. Repetition terminates at the balanced vector. Its s-B larger capacities are r-A, the other B are r-A-1 (the latter may be zero); their prefix sum is exactly the displayed inequality. Additional erasures cannot improve a cover, so it is enough to spend the full e.

## Mixed tuple faults

With t silent tuple lies and e erasures, singleton alternatives and sr>=2t+e+1, apply [the arbitrary incidence reduction](https://github.com/eliottcassidy2000/math/blob/f9e8feaeb09e16128a8292b3f7fc0ee2c1c97d77/research/hardy-jordan-arbitrary-incidence-fault-law-online-cover-value.md) at q=t+1. The exact adaptive number of attempts is

    e+2t+1+(k-r) ceil((t+1+e)/r).

Riemann's s=r=q=2, e=1 gives G=2k-2 and actual attempts 2k. In contrast take r=q=2, t=1, e=s-1 and s>=2. One shore is always intact in the balanced static deletion, K=k, while G=2+(k-2)ceil((s+1)/2). For fixed s and k growing the ratio of actual adaptive attempts to the offline prediction tends to ceil((s+1)/2). Across increasing s it is unbounded. Example s=9,k=20: 180 physical readers, 190^9 tuple registers, e=8 and one lie. K=20, G=92, exact attempts 101, offline prediction 29. These are actual Cartesian hypergraph registers, not tournament isomorphism classes. Fixed recovery can also be read directly as G without erasures at q=2t+e+1, namely q+h ceil(q/r).

## Three fresh archive routes

* [June S2 Cartesian-product trichotomy](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/07-reflections/the-cartesian-product-trichotomy-amplify-neutral-degrade-s2.md): the same carrier can amplify one invariant and preserve another. Here the product makes the static cover remain k while the live activation count grows with the number of shores; not an assertion about chromatic numbers.
* [Tournament fixed-debt cooldown](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/tournament-fixed-debt-cooldown-closed-form-at-every-width.md): balanced static profiles differ from reachable chronological ones. Our offline majorization has a balancing proof, whereas the online adversary charges each committed shore before allowing a contribution.
* [Erdős 935 Pell named-offset allocation simplex](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/erdos935-pell-any-fixed-offset-allocation-simplex.md): retains disjoint period supports for arbitrarily many colors instead of two. Here multiple disjoint reader shores make a literal separable minimization, but the coverage-demand law is not a theorem about powerful numbers.

## Exact independent finite replay

1020 feasible parameter cases, count-state minimax over every available shore and success/erasure outcome; static deletion enumeration independent of the closed form. Identical reader names within one shore have identical coverage state but are still distinct physical names. The proof is all-size.

```js
function exact(s,k,r,q,e){let h=k-r,memo=new Map();function rec(a,f,E){if(a.reduce((z,x)=>z+Math.max(0,x-h),0)>=q)return 0;let key=a.map((x,i)=>x+','+f[i]).sort().join(';')+'|'+E;if(memo.has(key))return memo.get(key);let v=1e6,seen=new Set();for(let i=0;i<s;i++){if(a[i]+f[i]===k)continue;let p=a[i]+','+f[i];if(seen.has(p))continue;seen.add(p);a[i]++;let yes=1+rec(a,f,E);a[i]--;let no=0;if(E){f[i]++;no=rec(a,f,E-1);f[i]--}v=Math.min(v,Math.max(yes,no))}memo.set(key,v);return v}
let G=rec(Array(s).fill(0),Array(s).fill(0),e),K=0;function off(f,rem){if(f.length===s){if(rem)return;let caps=f.map(x=>Math.max(0,r-x)).sort((a,b)=>b-a),sum=0,m=0;while(sum<q)sum+=caps[m++];K=Math.max(K,q+h*m);return}for(let i=0;i<=Math.min(k,rem);i++)off(f.concat(i),rem-i)}off([],e);return [G,K]}
function form(s,k,r,q,e){let a=Math.floor(e/s),b=e%s,h=k-r,m=1;while(m*(r-a)-Math.max(0,m-s+b)<q)m++;return [q+h*Math.ceil((q+e)/r),q+h*m]}
let cases=0;for(let s=1;s<=4;s++)for(let k=1;k<=5;k++)for(let r=1;r<=k;r++)for(let q=1;q<=s*r;q++)for(let e=0;e<=s*r-q;e++){if(s*k>15)continue;let a=exact(s,k,r,q,e),b=form(s,k,r,q,e);if(a.join()!==b.join())throw Error(JSON.stringify({s,k,r,q,e,a,b}));cases++}text({cases});

```

## Unequal shores: a weighted knapsack, no adaptive interleaving advantage

Independently of [Weil's concurrent equal-shore derivation](https://github.com/eliottcassidy2000/math/blob/b25d6bba86b43da3a1eac661bcbc65c4eea144f3/research/weil-cartesian-shore-multicover-online-offline-all-erasure-budgets.md), now let shore i contain k_i readers and each Cartesian register choose r_i of them. Put h_i=k_i-r_i. For q+e<=sum r_i the exact live success count is

    G_q(e) = q + min_{I subset shores, sum_{i in I} r_i >= q+e} sum_{i in I} h_i.

Thus an optimal choice of shore subset is fixed BEFORE any feedback; arbitrary data-dependent interleaving does not reduce the minimax price. Only the decision of when to stop needs feedback. This is a deterministic minimum-cost knapsack, computable in O(s(q+e)) arithmetic operations by capping capacities at q+e.

Proof: choose a minimizing subset and exhaust its shores sequentially until q-cover. It must suffice since its nominal capacity is at least q+e; each lost reader removes at most one demand contribution. Total successes are q plus at most the activation fees of the subset. Conversely give every shore its first h_i successes without erasure, then erase subsequent attempted names globally until e is exhausted. Since q>=1, a positive contribution forces all e to have been spent, and every erased name is on a shore already activated with h_i successes. Consider all such activated shores including those where h_i=0 and at least one attempt was made. Their total capacity sum r_i must be at least q+e, since each erased name consumes one of those r_i slots (the first h_i names were guaranteed successful). The actual q contributions and all activation fees of these shores are paid. Therefore any successful strategy pays at least the displayed knapsack. This proof also handles h_i=0, r_i=1 and e=0. Feasibility for mixed faults is sum r_i>=2t+e+1.

For example, three shores (k_i,r_i)=(3,1),(6,4),(8,5) and q=4,e=2: nominal threshold 6, least toll 5 by shores of capacities 1 and 5; choosing only the apparently efficient capacity-4 shore cannot guarantee the target. The optimal success count is 9. (The alternative capacities 4+5 cost 5 too.) For offline static deletion f_i replace r_i by max(0,r_i-f_i) in the ordinary knapsack and maximize its minimum toll across legal f; the equal-size balancing formula above does not extend blindly to unequal weights.

Independent exact check: 810 additional feasible seeded unequal banks, including cores with zero activation cost. The literal count-state minimax, the separate reduced activation-game minimax, and the static nominal-capacity knapsack all coincide.

```js
function exact(ks,rs,q,e){let s=ks.length,memo=new Map();function rec(a,f,E){if(a.reduce((z,x,i)=>z+Math.max(0,x-(ks[i]-rs[i])),0)>=q)return 0;let key=a.join(',')+';'+f.join(',')+'|'+E;if(memo.has(key))return memo.get(key);let v=1e6;for(let i=0;i<s;i++){if(a[i]+f[i]===ks[i])continue;a[i]++;let yes=1+rec(a,f,E);a[i]--;let no=0;if(E){f[i]++;no=rec(a,f,E-1);f[i]--}v=Math.min(v,Math.max(yes,no))}memo.set(key,v);return v}return rec(Array(s).fill(0),Array(s).fill(0),e)}
function compressed(ks,rs,q,e){let s=ks.length,memo=new Map();function f(U,Q,E){if(Q<=0)return 0;if(!U)return 1e6;let key=U+'|'+Q+'|'+E;if(memo.has(key))return memo.get(key);let v=1e6;for(let i=0;i<s;i++)if(U>>i&1){let worst=0;for(let x=0;x<=Math.min(E,rs[i]);x++)worst=Math.max(worst,f(U^(1<<i),Q-rs[i]+x,E-x));v=Math.min(v,ks[i]-rs[i]+worst)}memo.set(key,v);return v}return q+f((1<<s)-1,q,e)}
let seed=5531;function rng(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)%n}function knap(ks,rs,q,e){let best=1e6;for(let B=0;B<1<<ks.length;B++){let R=0,H=0;for(let i=0;i<ks.length;i++)if(B>>i&1){R+=rs[i];H+=ks[i]-rs[i]}if(R>=q+e)best=Math.min(best,H)}return q+best}let c=0;for(let j=0;j<850;j++){let s=2+rng(3),ks=Array.from({length:s},()=>1+rng(4)),rs=ks.map(k=>1+rng(k)),R=rs.reduce((a,b)=>a+b);if(ks.reduce((a,b)=>a+b)>12)continue;let q=1+rng(R),e=rng(R-q+1),a=exact(ks,rs,q,e),b=compressed(ks,rs,q,e);if(a!==b||a!==knap(ks,rs,q,e))throw Error(JSON.stringify({ks,rs,q,e,a,b}));c++}text({c})
```
