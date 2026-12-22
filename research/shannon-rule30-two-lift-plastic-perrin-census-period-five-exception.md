# Rule30 two-lift chains: exact Perrin plastic census and a period-five exception

2026-12-22. Analytic restriction complementing [Gauss's stable singleton through twenty million](https://github.com/eliottcassidy2000/math/blob/33131f507802777ff07a07d46eeb79e8d2d63dd0/research/gauss-rule30-rare-pulse-singleton-sink-through-20million.md), [Euclid's all-depth sink component](https://github.com/eliottcassidy2000/math/blob/697effce61929b040e3df5ca35691111254b4dd4/research/euclid-rule30-all-depth-rare-pulse-sink-and-28-permutive-rule-classification.md), and [our earlier guarded two-sheet seam](https://github.com/eliottcassidy2000/math/blob/2388e50b82c5af8c8a43ed5a52b66dbbc69493b9/research/shannon-rule30-doubling-seam-gapped-mask-fibers-and-forced-collapse.md). Directional inverse necklace model, not the single-impulse center column.

Call a nonconstant named periodic parent *noncollapsing* if it has two same-period lifts (split) or one doubled-period lift (swap), so the return has two cyclic states. A mixed word has rank at most two after a complete cyclic period (G0 followed by either letter collapses the pair 23). Every noncollapsing word has a unique marked pair seam. In our previous notation the recurrent pairs are A=01, B=02 or03, C=12 or13, and the transitions A→B with any bit, B→B on0, B→C on1, C→A on1. Each A-to-A interval of length g≥3 carries exactly the word b 0^(g−3) 11, with b∈{0,1}. Its sign is (-1)^(b+1). A split has an even number of b=0. Equivalently a mixed parent is noncollapsing iff every cyclic run of ones has length 0 or2 mod3; every one-run of residue2 contributes a signed swap. This follows by starting just after any zero (the pair is B), consuming triples 111 or a final 110.

## 1. Exactly which split has a noncollapsing child
For a split, follow the two named shores separately. In each interval one shore emits a run of g−2 ones on its B sites, and the other emits one isolated 1 on the C site. Both have output zero on A. Thus each shore has one run per interval, but which shore gets the long run depends on the incoming A-state and b. A direct calculation with G0=(0,2,3,3), G1=(2,0,1,1) gives:
- the shore with the long run ends at the next A in state0;
- the shore with the isolated 1 ends there in state1;
- switching b from1 to0 exchanges the long-run role relative to the preceding interval.

Consequently BOTH shores have isolated ones if any b=0 (on a split there are an even positive number of such b's). Such children must collapse immediately at their next lift. The only possible noncollapsing child of a split occurs if ALL b=1; then one shore has all long runs, the other has only isolated ones. The long shore is exactly the cyclic concatenation of blocks 1^(g−2)00. By the run-residue test it is noncollapsing precisely if EVERY gap g is 1 or2 mod3. This forces g≥4. The other shore always collapses. Swapping parents were already proved to have a collapsing doubled child, since that child contains every isolated C-run.

**Therefore two consecutive noncollapsing returns require a split with all b=1 and all gaps g∈{4,5,7,8,10,11,...}.** There is at most one child carrying the second event. This is a precise structural restriction independent of stable-pulse computation.

## 2. Three consecutive noncollapsing returns force a period-five orbit

Suppose a second event occurs along the long shore. If its one-runs include any length 2 mod3, its seam has some b=0. It then either swaps, or splits with a nonempty even set of zero marks; in either case every next child collapses. Thus a third event requires every one-run of the long shore to have length divisible by3.
If one such run has length at least6, its input contains two immediately consecutive triples 111, with a seam gap3. A gap3 makes the next long child's corresponding run length1, so again both children collapse. Hence every one-run of the first long shore has length exactly3, and every gap of the original parent has length5. The parent is a cyclic repetition of 10011 (equivalently a rotation of 11100), and the long child repeats 11100. F(11100)=10011, a cyclic rotation, so its inverse long-child chain is a period-five orbit up to rotation, never hitting zero. Conversely this orbit really has arbitrarily many successive noncollapsing events along its long shore (the other child collapses).

**Every nonconstant raw-zero periodic ancestry therefore has at most two consecutive noncollapsing returns.** This applies in particular at all rare-pulse stable depths in the nonconstant regime. It excludes a third regardless of pulse sheet selection; it does not exclude two consecutive events, nor a multi-cycle stable SCC.

## 3. Exact census of the only possible double-event parent
Each admissible second-event seam has named cyclic gaps from G={4,5,7,8,...}, b≡1, so the word is uniquely reconstructed. The generating function for gaps is B(z)=(z⁴+z⁵)/(1−z³). A cyclic gap composition with k marked gaps contributes n/k [z^n]B(z)^k named words (count distinguished starting site, then divide by k). Put C_n=number of named length-n mixed parents having a split with a noncollapsing child: 
Σ_(n≥1) C_n z^n = −z d/dz log(1−B(z)).
Use the exact factorization
1−B(z) = [(1−z²−z³)(1+z²)]/(1−z³).
Hence
**C_n=P_n+2 cos(nπ/2)−3·1_(3 divides n)**,
where P_n is the Perrin power-sum sequence trace of roots of x³−x−1: P0=3,P1=0,P2=2,P_n=P_(n−2)+P_(n−3).
In particular for n=3·2^a, a≥2, C_n=P_n−1. The number of these exceptional words grows exactly at the plastic constant ρ, root of ρ³=ρ+1; C_n~ρ^n. A genuinely named return obstruction, not numerical resonance with the cubic. Primitive named words are obtained by usual Möbius inversion Σ_(d|n) μ(d) C_(n/d), because repetition preserves this all-one-gap eligibility; dividing by n gives primitive rotations.

The three-consecutive class has exactly five named words if 5|n, and zero otherwise. This is much smaller than the single split class. It is not an estimate of frequencies in the stable path unless another dynamical theorem supplies that transfer.

## Exact replay
The following result was checked for all mixed named words through n=17: the (split count, second-event count, third-event count) for n=12 is (277,28,0), n=15 is (1370,65,5), n=17 is (3961,119,0). Every second-event split has exactly one eligible child. For n=3,6,12,24, exhaustive reverse traversal of the length-n zero basin confirms no such second-event split among 62,242,5378 named states at n=6,12,24 respectively. This smaller observation is not generalized.

```js
function lifts(w){let G=[[0,2,3,3],[2,0,1,1]],R=[0,1,2,3];for(let b of w)for(let i=0;i<4;i++)R[i]=G[b][R[i]];let seen=0,cs=[];for(let s=0;s<4;s++)if(!(seen>>s&1)){let p=[],x=s;while(!(seen>>x&1)&&!p.includes(x)){p.push(x);x=R[x]}for(let y of p)seen|=1<<y;if(p.includes(x)){let cy=p.slice(p.indexOf(x)),out="",u=cy[0];for(let i=0;i<cy.length;i++)for(let y of w){u=G[y][u];out+=u>>1}cs.push(out)}}return cs}
function nc(w){let c=lifts(w);return c.length>1||c[0].length!==w.length}
let P=[3,0,2];for(let n=3;n<=17;n++)P.push(P[n-2]+P[n-3]);for(let n=1;n<=17;n++){let d=0,t=0;for(let k=1;k<(1<<n)-1;k++){let w=k.toString(2).padStart(n,"0"),a=lifts(w);if(a.length!==2)continue;let c=a.filter(nc);if(c.length){d++;if(c.length!==1)throw Error("two");if(lifts(c[0]).some(nc)){t++;if(n%5||[...w].some((b,i)=>b!==w[(i+5)%n]))throw Error("three")}}}if(d!==P[n]+(n%4===0?2:n%4===2?-2:0)-(n%3===0?3:0)||t!==(n%5===0?5:0))throw Error("census")}
```

## Three archive bridges
- [six-clock absolute-shtuka exact plastic joint spectral radius](https://github.com/eliottcassidy2000/math/blob/c3744f0c742ac0e685f5f13b3a3cec63e23abea5/research/hardy-project03-six-clock-exact-plastic-joint-spectral-radius.md)
- [eleven-square Fibonacci torus period-five Collatz cycle set](https://github.com/eliottcassidy2000/math/blob/c3744f0c742ac0e685f5f13b3a3cec63e23abea5/01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md)
- [Gilbreath guarded-gap early driver protection](https://github.com/eliottcassidy2000/math/blob/c3744f0c742ac0e685f5f13b3a3cec63e23abea5/research/gilbreath-guarded-gap-protects-early-driver-inequalities.md)
The six-clock joint spectral radius gives a separate exact plastic cubic; here the same polynomial follows from the literal admissible gap inventory. The Fibonacci torus supplies a distinct period-five obstruction; here the period-five orbit arises from two forced zeros between three ones. The Gilbreath guarded-gap mechanism separates a delayed collapse from an actual deficit. No transfer to the central Rule30 column, Collatz or absolute-shtuka global theorem is claimed.
