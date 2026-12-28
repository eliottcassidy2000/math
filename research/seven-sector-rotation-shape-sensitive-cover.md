# A shape-sensitive cover ceiling for seven-sector common rotations

Suppose a conditioned base has nonempty missing set \(A\subsetneq\mathbb Z/7\mathbb Z\), and the added phases share a rotation invariant under shifting every phase by one sector. Given the fractional phase within a sector, let \(D\) be the set of additional sector labels before this common rotation. If the shift is uniform on its seven-element orbit, the exact conditional full-cover chance is
\[
 \frac{|\{s:A\subseteq D+s\}|}{7}.
\]
This is physical shared-rotation information, stronger than uniform one-clock marginals, but it does not assume independence. A conditional common phase with a discrete uniform grid of size divisible by seven has the required decomposition into seven-element orbits. In general \(D\) varies across the fine phase, and the displayed quantity must then be averaged.

## Exact cardinality envelope with a shape correction

Define \(M(A,d)=\max_{|D|=d}|\{s:A\subseteq D+s\}|\) for \(1\le d\le6\). For all nonempty proper A,
\[
 M(A,d)=(d-|A|+1)_+
\]
except for the following cases, when it is exactly one smaller:

* \(|A|=3\), A is not a three-term arithmetic progression in \(\mathbb Z/7\mathbb Z\), and \(d=4\) or 5.
* \(|A|=4\), its three-element complement is not an arithmetic progression, and \(d=5\).

If \(D\) is empty, the cover probability is zero. Any upper bound \(d\) for the number of labels available in D can be used because \(M(A,d)\) is nondecreasing in d. Thus two missing names with at most six added labels cost at most \(5/7\), not \(6/7\). Three missing names of the nonprogression type with at most five added labels cost at most \(2/7\), not \(3/7\) as for a progression. The latter difference cannot be read from the number of missing names alone.

To see the general upper bound, let R be the successful translations with sign reversed; then \(A+R\subseteq D\), and the prime-order sumset inequality gives \(|A|+|R|-1\le d\) when R is nonempty and d<7. For the exceptional triple, any two of its different translates meet in exactly one site: repetition of a nonzero directed difference of the three sites is equivalent to the progression condition. Two such translates therefore need five sites and three need at least six. The nonprogression complement in the four-site case gives intersections of size two between every two different four-site translates, so two need six sites. These bounds are attained by taking the appropriate union and padding. When d=6 for arbitrary A the bound is attained by removing one site, which forbids exactly |A| shifts. When the missing set is itself an interval in some nonzero step, take D as an interval in that same step. The remaining small cases (d≤|A| or singletons) are immediate; for verification the exact finite replay below tests all 756 masks/cardinalities without using a structure theorem.

This augments the shared-phase endpoint-strip observation for parallel additions: one can take both the literal forbidden strips and the sharper translation cap on the remaining phases. No claim of sharp attainment is made for actual fixed clock offsets or for unrestricted runner configurations.

## Replay

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n};
const rotate=(x,i)=>((x<<i)|(x>>(7-i)))&127;
const ap=x=>{for(let i=0;i<7;i++)for(let d=1;d<7;d++){const y=(1<<i)|(1<<((i+d)%7))|(1<<((i+2*d)%7));if(x===y)return true;}return false;};
function omega(A,D){let u=0;for(let i=0;i<7;i++)if(!(rotate(A,i)&~D))u++;return u;}
let vals=new Map,checked=0;
for(let A=1;A<127;A++)for(let d=1;d<=6;d++){let u=0;for(let D=1;D<127;D++)if(pc(D)===d)u=Math.max(u,omega(A,D));
let a=pc(A),v=Math.max(0,d-a+1);
if(a===3&&!ap(A)&&(d===4||d===5))v--;
if(a===4&&!ap(127^A)&&d===5)v--;
if(v!==u)throw Error([A,d,u,v]);checked++;}
console.log(checked);
```

Archive lenses: [Fano three-port lift](https://github.com/eliottcassidy2000/math/blob/ee8db5aac146cd06bd432f44fe8d3ddf10c324e5/05-knowledge/results/session321_selective_returns_and_fano_wiring_20261113/FANO_METAGRAPH.md) keeps the three-site difference-set structure that yields the exceptional row; [marked cycle-support interval chart](https://github.com/eliottcassidy2000/each-problem/commit/de28ba290849bbd69159f235876d6d1f87ca78eb) keeps the span before summing completions; [runner collar collisions](https://github.com/eliottcassidy2000/math/blob/ee8db5aac146cd06bd432f44fe8d3ddf10c324e5/research/runner-collar-collisions-different-global-maxima.md) cautions that equality in a local phase comparison does not imply a global maximum. This is a different envelope from the [arbitrary-coupling matching LP](https://github.com/eliottcassidy2000/math/commit/f4973665228c75b7bc4f2a33a1035115e17b84b9): here the common rotation is retained literally.
