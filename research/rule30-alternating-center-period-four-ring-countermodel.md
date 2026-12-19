# Rule 30: a seven-site countermodel to strip-only exclusion of alternation

In the [alternating-center strip model](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md), use the precise Rule 30 local update L XOR (C OR R). On the cyclic seven-site ring there is an exact orbit of period four:
```
1111101
0000001
1000011
0100110
```
The fourth transition repeats the first row. Repeat each row periodically in space to obtain an actual bi-infinite Rule 30 solution. Site zero alternates 1,0,1,0. Its right neighbor at the two zero phases alternates 0,1. Thus the right-strip language contains the constant gap word 111… (one omitted sample between marks) at **every width**, not just widths tested numerically. In particular no collection of right-strip forbidden words, even unbounded in width, can exclude center alternation unless it uses a further property of the initial single-impulse orbit. A bound on a rare gap type remains meaningful but does not remove this model.

**Exact small temporal-period classification.** Encode each column by its temporal bits starting at bit zero and suppose the whole spacetime is temporally p-periodic. For current/right words (c,r) the unique next pair to their left is
```
(c,r) → (rot(c) XOR (c OR r), c),
```
where rot(c) has bit t equal to c at phase t+1 (mod p). A bi-infinite spatial configuration must lie on a cycle of this finite functional graph: any pair having arbitrarily deep antecedents is on a cycle, since the graph is finite and functional. For p=2 its only cycles are zero and the stationary spatial checkerboard. For p=4 it has exactly 6 cycles, of lengths 1,2,7,7,7,7. The four length-seven cycles are time shifts of the displayed orbit. Thus temporal period four and spatial period seven are both minimal among *globally temporally period-dividing-four* witnesses; period-two global behavior cannot give an alternating named column. This does not compare global period-three or other odd periods, which cannot support a period-two column at all.

**Why this isn't a counterexample to the prize.** Two adjacent fully periodic columns to the right of the expanding single-impulse left tip would force the whole left half to be periodic by the same inversion. Their common period is inherited at every site without increasing the start time. The finite support at that start then contradicts the ever-expanding left edge. The seven-site witness has no vacuum left tail. A right-strip argument needs such information, not only improved resolution of the permissible gap language.

Independent replay:
```js
for (const p of [2,4]) {
  const m=1<<p,mask=m-1,seen=new Uint8Array(m*m),lens=[];
  function F(z) {
    const c=z>>p,r=z&mask;
    return ((((c>>1)|((c&1)<<(p-1)))^(c|r))<<p)|c;
  }
  for(let z=0;z<seen.length;z++){
    let path=[],i=z;
    while(!seen[i]){seen[i]=1;path.push(i);i=F(i)}
    const j=path.indexOf(i);
    if(j>=0)lens.push(path.length-j);
    for(const v of path)seen[v]=2;
  }
  if(lens.sort((a,b)=>a-b).join()!==(p===2?"1,2":"1,2,7,7,7,7"))throw Error(lens);
}
function next(s){
  return [...s].map((_,i)=>+s[(i+6)%7]^(+s[i]|+s[(i+1)%7])).join("");
}
const rows=["1111101","0000001","1000011","0100110"];
if(rows.some((s,i)=>next(s)!==rows[(i+1)%4]))throw Error("orbit");
```

Archive analogies: the [Paley 7 triangular torus](https://github.com/eliottcassidy2000/math/tree/main/research/numerology) is a separate small periodic quotient, not the source of these rules; the [Gilbreath local seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) likewise distinguishes a local witness from realization by the specified initial row; the [marked tower parity phase](https://github.com/eliottcassidy2000/math/blob/a35a5da74cbe263823350c083c5bfb6fd8c7dfb9/research/marked-tower-labelled-arity-parity-anti-period.md) separately shows why a two-phase report can hide a longer full state.

## The same gap word is impossible eventually from the single impulse

The difference between the unrestricted and marked problems can be proved for the very same gap word, without evaluating a wider strip. Name the center C, neighbor R, and next neighbor U. Sample at the times s where C(s)=0, so center alternation has C(s+1)=1. Rule 30 yields
```
R(s+1) = R(s) OR U(s),
R(s+2) = 1 XOR (R(s+1) OR U(s+1)).
```
Thus R(s)=1 forces R(s+1)=1 and R(s+2)=1 forces R(s+1)=0. Only the sampled transition 00 can leave the intermediate R bit unknown (the transition 11 is impossible). In particular the infinite sampled string 0101… forces a full periodic neighbor column: R is 0,0,1,1 up to phase. Those two periodic columns propagate temporally periodic data all the way left by inversion, contradicting the impulse left tip. Hence **eventual all-one gaps are impossible on the single-impulse orbit under eventual center alternation**, even though they survive every unrestricted local strip check.

There is a finite version. Suppose C agrees with its alternating pattern on [t,t+L] and the sampled pattern R has successive zeros and ones alternating on that interval, with both endpoints being sampled phases. The intermediate bits are then fixed and C,R are four-periodic on this entire interval. At offset −j, period four follows on [t,t+L−j]: the inversion uses only phase s and s+1, losing one tick per column. If L≥t+8, take j=t+4. The value at site −(t+4) is zero at time t and exactly one at time t+4 for the single-impulse orbit. Contradiction. Thus L<t+8. This is a bound depending on the marked start time, not a finite universal forbidden block for actual alternation. It places a precise finite boundary on a distinction the unrestricted graph cannot detect.
