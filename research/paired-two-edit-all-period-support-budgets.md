# All support budgets for paired two-edit verifier periods

The [large-period frontier](paired-two-edit-period-support-budget-frontier.md) leaves open the budgets where isolated probes can compete. Their contribution can be computed: a surviving singleton can balance an opposite star one unit at a time, so the small-budget branch is **linear in the comparison budget**.

For P≥32 probes and a budget of 2+2e distinct supports including both shores, put E=min(e,P−2) and M=min(P,2E−P+4). Define H(M)=0 for M<6, H(6)=3, and for M≥7 let H(M) be Shannon's formula floor((M−2)^2/4) minus 1, 2, or 5 according as M is odd, 0 mod 4, or 2 mod 4. Among paired two-edit banks with a positive exact level, the largest possible least period is exactly
```
max(1, E, H(M)).
```
In particular below half the linear edge budget the best period can still grow, but it grows only like E; the quadratic branch begins to dominate once the effective two-component size is about sqrt(P). The formula includes **at most** the stated number of supports; an extremizing verifier need not spend every allowed row once the unrestricted maximum is reached.

## Upper bound and witnesses

If e≥P−2 the result follows directly from [the unrestricted maximum](https://github.com/eliottcassidy2000/abstract-structures/blob/b0887f9e83e8946f70f31641c5b7edc0c9b0fb64/abstract-concepts/two-edit-paired-verifier-exact-largest-period.md), so take e≤P−2. Work in the equality-component quotient after discarding pinned components.

- A surviving balanced component gives an exact level m equal to either shore count in that component. It required at least 2m−1 exchanges, hence m≤e if e≥1.
- If a singleton survives, either there is a balanced component, or there is a component of opposite imbalance to the singleton (otherwise no positive balanced population exists). If the opposite component is itself a singleton the period is one. Otherwise it has p≥1, q>p on the singleton's opposite shore, after naming shores appropriately. One copy can be balanced by q−p singleton copies, giving exact level q. The opposite component needed at least p+q−1≥q exchanges, so this also bounds the period by e.
- If neither case applies, use two opposite imbalanced components. Their total size L≤M by the coverage argument in the [large-period frontier](paired-two-edit-period-support-budget-frontier.md). Each has a minority probe, so L≥6. The bank period divides the primitive exact level from this pair. If the two absolute imbalances are a,b and minority counts are c,d≥1, that exact level is (ab+ad+bc)/gcd(a,b), with a+b+2(c+d)=L. The largest such value over L≤M is H(M).

For M≥32 the last statement follows by padding with pinned probes to use Shannon's unrestricted upper bound, and the two-star formula attains it. For 6≤M≤31 the finite formula is checked by the following exact loop, which uses no tournament census.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let M=6;M<32;M++){
 let best=0;
 for(let a=1;a<=M-5;a++)for(let b=1;a+b+4<=M;b++)
  for(let c=1;a+b+2*c+2<=M;c++)for(let d=1;a+b+2*c+2*d<=M;d++)
   best=Math.max(best,(a*b+a*d+b*c)/gcd(a,b));
 const want=M===6?3:Math.floor((M-2)**2/4)-(M%2?1:M%4===0?2:5);
 if(best!==want)throw Error([M,best,want]);
}
~~~

To attain E=e≥1, make a single component with counts (1,e), use its e star edges, and put all leftover probes on the first shore as free singletons. There is at least one leftover slot, so exactly the multiples of e are attainable: the second shore weighs e times the common star weight and the singleton shore can supply the difference. The e=1 case agrees with period one, which the two baseline rows alone can also attain. To attain H(M), realize its opposite pair of components, using at most M active slots, and pin the remaining slots two at a time. If the pair uses L≤M slots its total nonbase cost is L−2+ceil((P−L)/2)≤e. This covers all three terms in the maximum.

The support budget prices **integer periods**, not the positive-defect transient. The singleton branch differs from the two-star branch because cheap unused slots can balance a fixed component but cannot both remain free *and* preserve a large primitive period.
