# Stationary Rule210 orientation: exact adaptive total variation at every read budget

2026-12-22. Extends [Parmenides's adjacent-column Walsh law and optimal 3/4 reads](https://github.com/eliottcassidy2000/math/blob/c17313fff79584d5ed1775f71dc42334a93ad15c/research/rule210-stationary-adjacent-walsh-and-adaptive-orientation.md) and [Riemann's fixed-budget result](https://app.slack.com/archives/C0CR5PHT4LR/p1797946996144099). This is a sharp statement about stationary orientation testing, not worst-start mixing or the Rule30 center.

**Theorem.** For every integer m≥2, with arbitrary adaptive named row reads on either column, the optimal total variation between the forward and reversed read transcripts is
```
TV_m = 1/2 − [4^(1−floor(m/2)) + 4^(1−ceil(m/2)) + 4^(2−m)]/6.
```
An optimal policy starts with one bit on each shore. If they agree, concentrate all remaining reads consecutively on ONE shore. If they disagree, balance consecutive reads between the two. Any nonconstant observed column is already decisive up to the irreducible full-trace likelihood overlap, provided at least one opposite bit is read. No deeper feedback is needed. m=3,4,5,6,7 give respectively 1/4,13/32,57/128,245/512,997/2048. In particular this is a global optimum over arbitrary row choices, not just a finite window.

## 1. Signed measures and the all-agree obstruction

Let F be the stationary variable follower sign trace law. Each follower index j≥1 has probability 2^(−j), its top Newton coefficient is pinned 1 and the j lower coefficients are independent fair. Thus every F trace is nonconstant, and the law is sign symmetric. Let + and − denote constant traces; C is the fair mixture of + and −. For the complete pair, forward measure P is the equal mixture of
```
(+, C), (F,C), (−,F).
```
Q is its reflection. The signed measure P−Q on constant pairs (+,−) and (−,+) has masses ±1/6; on left-variable with named right sign y its signed component equals ±F/6, with sign positive for y=+; on right-variable the reflected component has the opposite sign. These components are mutually singular up to the constant pairs with equal signs, whose signed mass is zero. Hence ||P−Q||_TV=1/2.

For a bank of a≥1 distinct named rows of one F trace, let q_a denote its probability all reads agree. We use the sharp result q_a≥4^(1−a) with equality for consecutive rows. For completeness subtract the first Newton row from the remaining a−1 rows over F2. Scanning columns by increasing degree, at pinned degree j the all-agree probability is zero if the j-th column increases rank, and 2^(−previous rank) otherwise. Each j has weight 2^(−j). Moving a rank increment past an earlier dependent column in reverse order (so the increment occurs earlier) reduces the total: the contribution at j is replaced by one-quarter at j+1, and subsequent ranks agree. Thus put all a−1 increments at degrees 1,…,a−1. Consecutive rows realize those ranks by triangular Pascal action (translation of all row times leaves the F law invariant). The geometric tail is exactly 4^(1−a). Repeated rows cannot improve this bound.

## 2. Four constant leaves are the whole price of finite observation

Consider a deterministic adaptive decision tree. One may assume both shores have been read on every leaf: otherwise at the last read on a single-shore path, the two candidate measures agree on that one-shore transcript (even if it is nonconstant), so replace the last one-shore read by a read on the other side. This cannot decrease TV because the discarded single-shore branch had no signed mass, whereas the refined branch has nonnegative contribution. A tree that stops early can be padded using extra reads without decreasing TV. Randomized policies cannot improve the deterministic maximum after conditioning on the independent coins.

There are precisely four constant-consistent transcripts, one for each possible sign pair (x,y). For each of those paths the queried addresses are FIXED by the deterministic decision rule; a variable trace happens to agree on that bank with probability q_a or q_b. There is no independence assumption on the choices of addresses: on the all-agree path they are fixed.

On equal signs (+,+) or (−,−), the hidden left-variable and right-variable signed masses are opposite, of magnitudes q_a/12 and q_b/12. Aggregating them loses min(q_a,q_b)/12 of full TV. On opposite signs, the constant pair has signed mass magnitude 1/6, while both possible variable components have opposite signed mass of magnitude q_a/12 and q_b/12. As q_a+q_b≤2, aggregation loses (q_a+q_b)/12 of TV. These are exact losses from the full observation. Any leaf with a nonconstant observed shore and at least one opposite bit contains signed measure of fixed sign, so it loses nothing.

Hence each of the two equal-sign leaves loses at least 4^(2−m)/12: min(q_a,q_b) is smallest by maximizing one count to m−1. Each opposite-sign leaf loses at least [4^(1−floor(m/2))+4^(1−ceil(m/2))]/12: splitting the counts evenly minimizes the sum of these exponentials. Add all four losses, subtract from 1/2, and obtain the theorem. Both choices are simultaneously attained after the first left/right signs are read. On the equal-sign branches concentrate consecutive reads; on the unequal branches distribute consecutive reads evenly. Upon finding a nonconstant trace, any remaining reads can be omitted. The lower argument allows the choice of which side is queried first, the positions, and every later action to depend on earlier signs.

## 3. Exact consequences

For even m=2r, defect from full TV is [2·4^(1−r)+4^(2−2r)]/6; for odd m=2r+1 it is [(5/4)4^(1−r)+4^(1−2r)]/6. Compared with the optimal fixed-bank defect 2^(1−m), the adaptive leading relative defect ratios are respectively 2/3 and 5/6, with the extra smaller term exact. The advantage first becomes strict at m=4. At m=5 the exact adaptive transcript TV is 57/128, not a new Moore graph invariant.

## 4. Three distinct archive mechanisms

- [31-slot Fermat phase tree and branch-volume gate](https://github.com/eliottcassidy2000/abstract-structures/blob/a3109a3e987fb9f9ad5f206489926dd670562ca8/abstract-concepts/fermat-phase-adaptive-budget-before-choosing-a-split.md): immediate balance is not sufficient because both child capacities matter. Here each of four named leaves has its own optimal allocation; blindly balancing all branches wastes reads.
- [Erdős #592 bounded-wing adaptive reservoir](https://github.com/eliottcassidy2000/abstract-structures/blob/a3109a3e987fb9f9ad5f206489926dd670562ca8/abstract-concepts/erdos592-adaptive-bounded-wing-roots.md): choosing after the already exposed bounded wing changes the quantifiers from one universal choice to a feasible family of local choices. Here a single fixed bank cannot implement the two different sign-dependent allocations.
- [Order-12 mixed-clock late dissent witness cover](https://github.com/eliottcassidy2000/abstract-structures/blob/a3109a3e987fb9f9ad5f206489926dd670562ca8/abstract-concepts/adaptive-late-dissent-witness-multicover.md): the truthful transcript can itself certify a lower bound, while errors are paid by the last still-confusable rival. Here the four constant transcripts are the complete residual-confusion ledger, with exact probability weights instead of adversarial faults.

Numerical echo: [the archived n=8 tournament tiling H-distribution](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/05-knowledge/results/h_dist_n8.out) counts 475 tilings with H=57. This is not an equivalence with the numerator 57.

## 5. Independent finite replay

Compute exact F masses on each width w≤6 (common denominator D=2^(2w)), enumerate all transcript signed measures, and optimize every adaptive branch by dynamic programming with integer arithmetic. All 18 cases w=3,…,6 and m=2,…,w+1 match the formula; the proof above is not limited by that sample.

```js

function replay(w){
 const F=new Int32Array(1<<w),D=2**(2*w),ones=(1<<w)-1;
 for(let j=1;j<w;j++)for(let low=0;low<(1<<j);low++){
  let coef=low|(1<<j),word=0;for(let t=0;t<w;t++){let bit=0;for(let a=0;a<=j;a++)if((a&t)===a)bit^=(coef>>a)&1;word|=bit<<t}F[word]+=D/4**j;}
 for(let i=0;i<F.length;i++)F[i]+=2;
 if(F.reduce((a,b)=>a+b,0)!==D)throw Error("F mass");
 // bit 1 is sign +, bit 0 sign -. total mass 6D.
 const P=new Int32Array(1<<(2*w));function add(x,y,z){P[x|(y<<w)]+=z}
 add(ones,ones,D);add(ones,0,D);
 for(let x=0;x<F.length;x++){add(x,ones,F[x]);add(x,0,F[x]);add(0,x,2*F[x]);}
 const n=2*w, pow=Array.from({length:n},(_,i)=>3**i), states=3**n;
 const diff=new Int32Array(states),vis=new Uint8Array(states);
 function enc(x){let v=0;for(let i=0;i<n;i++)v+=(1+((x>>i)&1))*pow[i];return v}
 for(let x=0;x<P.length;x++){let y=(x>>w)|((x&ones)<<w);let k=enc(x);diff[k]=P[x]-P[y];vis[k]=1;}
 function mass(k){if(vis[k])return diff[k];let i=0;while(Math.floor(k/pow[i])%3)i++;vis[k]=1;return diff[k]=mass(k+pow[i])+mass(k+2*pow[i]);}
 const mem=[];
 function opt(k,m){if(m===0)return Math.abs(mass(k));if(!mem[m])mem[m]=new Map();if(mem[m].has(k))return mem[m].get(k);let best=Math.abs(mass(k));for(let i=0;i<n;i++)if(Math.floor(k/pow[i])%3===0)best=Math.max(best,opt(k+pow[i],m-1)+opt(k+2*pow[i],m-1));mem[m].set(k,best);return best}
 let out=[];for(let m=2;m<=Math.min(w+1,8);m++){let A=Math.floor(m/2),B=Math.ceil(m/2),v=0.5-(4**(1-A)+4**(1-B)+4**(2-m))/6;let val=opt(0,m);if(val!==v*12*D)throw Error("adaptive "+w+" "+m+" "+val+" "+v);out.push([w,m,val,12*D,v]);}return out;
}
console.log([3,4,5,6].flatMap(replay));

```
