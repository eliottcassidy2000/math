# Seven-shore matching and bounded integral weights in the depth-six Moore model

Conditional on the degree-57 Moore graph, the eight-shore construction in [the 1737-tie proof](moore-depth-six-eight-shore-path-matching-1737.md) can be strengthened in two independent ways. First the actual comparison weights need only a small integral height. Second the seven-shore ordinary child matching (the raw 1736-tie bank) always exists. The latter does not yet give a positive-tie construction at 1736, because the seven-shore rainbow center cuts must still be repaired.

## 1. Integral sign-separation cost

For the 1737 tree, take the eight exterior variables l_j in the branch-constant -8 vector. Every tree cut is a nonzero integral linear form in these variables after the two-child repairs. All pin cuts are automatically positive for positive l_j. Only the 57 center cuts need avoiding.

For any collection of m nonzero integral linear forms in b variables, there exist positive integers l_j with sum l_j <= b+m such that none vanishes. Order the variables. Assign each form to its last nonzero variable. At step j, each assigned form forbids at most one integer value of l_j, so choose the least positive integer not forbidden. If m_j forms were assigned then l_j <= m_j+1. Sum over j. This argument is constructive and remains in the original marked lattice, not just its rationalization.

Here b=8, m=57, hence sum l_j <=65. The tree flow weights are the absolute cut sums. A selected center has at most 56 path roots plus one extra child, all in its own shore; its cut coefficients are counts minus one. An exterior center cut has coefficients -1 away from its own shore and remaining leaf count minus eight in its own shore. Every coefficient has absolute value <=57. Pin cuts use at most two exterior children. Thus every positive integer tree weight is <=57*65=3705. This bounds the positive relation weights, before the common scalar normalization needed for the geometric tie representation. The point–plane gluing result of Euler (84 paired directions in the discriminant quotient) is another illustration of why marked comparisons must transport the actual cross-pairing rather than just a scalar count.

## 2. Seven-shore ordinary matching

Take b=7 exterior shores, t=50 pruning shores. Their leaf-induced exterior graph has degree six and no -8 eigenmode. The pin rank is 1672-55*7=1287, leaving 1513 deleted pruning leaves. Let a0 be the number of singleton paths in a minimum pin-path cover chosen to minimize singletons; let y=2g-a0 be the number of all endpoints, where g is the number of paths. They induce a matching and at least a0 vertices have degree zero. The leaf-graph spectral bound gives mean degree at least y/50-8 (using its actual 3192/64<50 denominator). Its mean degree is at most 1-a0/y. Hence

    y²-450y+50a0 <= 0.

Write Y(a) for the largest integer y<=450 satisfying y²-450y+50a<=0, and put H(a)=1513+floor((Y(a)-a)/2). For singleton subsets of size a, monotonicity gives at most H(a) selected output labels (deleted vertices plus middle vertices of length-three paths). The original singleton energy inequality now gives a0<=97 and hence g<=267, as checked below.

The crucial additional improvement is integral energy, rather than continuous Cauchy: T integer incidences on N labels require squared degree at least

    E(T,N)=(2q+1)T-q(q+1)N, q=floor(T/N).

For p requested paths, a singleton requests, s=2p-a<=Y(a), their endpoint set induces e<=p-a edges. The leaf adjacency squared norm is at most 56s+s²-E(s,50)-2e, since the counts of endpoints across the 50 shores have square sum at least E(s,50). The selected endpoints themselves contribute 2e; the remaining selected vertices contribute at least E(49s-2e,2800-s). Consequently the squared degree sum on exterior child labels is at most

    N(s,e)=56s+s²-E(s,50)-4e-E(49s-2e,2800-s).

The singleton subset separately gives upper bound

    N0(a)=56a+a²-E(a,50)-E(49a,H(a)).

If Hall failed, at most p-1 child labels would contain the 7s incidences, requiring energy E(7s,p-1); the singleton incidences separately require E(7a,p-1). Also pair codegree at most one gives at least 49s/(s+6) neighbor labels. The following finite integer inequalities rule out Hall failure in every case. All tested products fit exactly within JS integer precision.

```js
function E(T,N) {
 if(T===0)return 0;if(N<=0)return Infinity;
 let q=Math.floor(T/N);return (2*q+1)*T-q*(q+1)*N;
}
const Y=a=>{
 for(let y=450;y>=a;y--)if(y*y-450*y+50*a<=0)return y;
 return -1;
};
let amax=0;
for(let a=1;a<=450;a++){
 let y=Y(a);if(y<0)continue;
 let N=1513+Math.floor((y-a)/2);
 // 49²/N+7/56 <= 56/a+49/50
 if(49*49*56*50*a+7*50*a*N <= (56*56*50+49*56*a)*N)amax=a;
}
if(amax!==97 || Math.max(...Array.from({length:98},(_,a)=>Math.floor((Y(a)+a)/2)))!==267)throw Error("bounds");
let count=0,short=0;
for(let p=1;p<=267;p++)for(let a=0;a<=Math.min(97,p);a++){
 let s=2*p-a;if(s>Y(a))continue;
 let T=p-1;if(49*s>T*(s+6)){short++;continue;}
 let H=1513+Math.floor((Y(a)-a)/2);
 if(a&&56*a+a*a-E(a,50)-E(49*a,H)<E(7*a,T)){short++;continue;}
 for(let e=0;e<=p-a;e++){
  let N=56*s+s*s-E(s,50)-4*e-E(49*s-2*e,2800-s);
  if(N>=E(7*s,T))throw Error([p,a,e,N,E(7*s,T)]);
  count++;
 }
}
if(count!==1543563||short!==6922)throw Error("census");
```

Thus a matching exists at seven exterior shores. This closes the previously failing ordinary Hall cases without introducing another exterior shore. The raw count is 3249-2800+1287=1736. To complete that count positively, the branch-constant flow still needs a protected assignment ruling out a center with exactly one child from each of seven exterior shores. The eight-shore proof remains the established positive construction.

## Transfer dictionary

The integer energy E is the Ferrers balanced-column readout: continuous square-energy estimates forget the remainder, and the exact staircase restores it. The singleton correction is a marked endpoint (rather than an unmarked set size) readout. The positive weight construction is an integral-lift avoidance argument; the relevant rank is the number of nonzero center forms, not the number of tree edges. This is analogous to the marked lift and excess-ideal discussions in absolute-shtuka work, without assuming an arithmetic height theorem.
