# Exact odd-prime recurrence for linked square guards

[The sharp 3-to-5 change](https://github.com/eliottcassidy2000/math/blob/bb8d88856cdae1c1ac7bd1ef1923d4878c0812b1/research/collatz-shared-square-guards-sharp-3-to-5-certificate-growth.md) extends to a finite alphabet criterion at every odd prime. This is a full-disk, unit-slope model for reads T−r_i. Define B_p(k) as the maximum size of an inclusion-minimal bank failing at precision p^(2k+1).

For a first-digit set D⊂F_p set A(D)=intersection of c+Q for c in D, with Q the squares including zero. Keep digit sets with A⊂D (allow equality) such that deleting any c∈D\A strictly enlarges A(D). Let m(a) be the largest |D\A| over such sets with |A|=a, or −∞ if absent. Then exactly
`B_p(0)=m(0),  B_p(k+1)=max_a (a B_p(k)+m(a)).`

**Necessity.** At even depth, an allowed first digit with no root is an automatic success. An allowed occupied digit carries only its own roots into the next, odd level; all other reads are already unit squares. Therefore a failing bank has A⊆D and needs a failing child at every digit of A. Every other occupied digit must hold just one root: removing one without changing occupancy cannot help. Removing such a digit must enlarge A, since all the old children still fail. At the odd level two distinct occupied next digits already form a failure certificate and any minimum bank in that case has size two. If only one digit is occupied, rescale by p² and use the even-depth child bound. Since two translated square sets always intersect modulo p, m(0)≥3, so the maximal odd-level contribution is B_p(k), not two.

**Attainment.** Choose a maximizing digit set in the recurrence. Give each c∉A one root, and give each a∈A a copy of an extremal bank in its single second-digit child (take second digit zero), scaled by p² and translated by a. Deleting a root from an active child opens that child; deleting an outside root creates a new allowed digit, either empty or with only one root. Both supply witnesses, which can be taken in Z_p by induction. At base choose a digit itself as witness after a deletion: if occupied the matching read is zero, otherwise all reads are unit squares. The recursion genuinely counts necessary reads, not all roots inspected. The branch constructions attain the stated precision whenever a nonempty active set realizes the recurrence.

| p | Nonempty m(a), in increasing a | Exact B_p(k) |
|--:|---|---|
| 3 | 3, 1 | k+3 |
| 5 | 3, 2, 0 | 3·2^k |
| 7 | 3, 2 | 2k+3 |
| 11 | 4, 2 | 2k+4 |
| 13 | 4, 3, 2, 0 | 4·3^k |
| 17 | 4, 4, 2, 0 | 4·3^k |
| 19 | 5, 3 | 3k+5 |

**Why tournaments versus graphs.** For p≡3 mod4 two distinct active digits would require both directions of their difference to be squares. Only one direction is available in the Paley tournament. Thus |A|≤1 and growth is at most linear. For p≡1 mod4 the active digits form a clique in the Paley graph, and a maximum clique D is itself an allowed set with A(D)=D. If ω is the clique number, the recurrence gives ω B_p(k)≤B_p(k+1)≤ω B_p(k)+p; consequently the exact exponential growth rate is ω. This measures the number of linked constraints at fixed depth; it does not show that an extremal bank occurs in a Collatz orbit.

```js
function frontier(p){
 const full=(1<<p)-1, Q=[...new Set(Array.from({length:p},(_,x)=>x*x%p))];
 const T=Array.from({length:p},(_,c)=>Q.reduce((a,x)=>a|1<<((x+c)%p),0));
 const I=new Uint32Array(1<<p);I[0]=full;const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const out={}, ex={};
 for(let D=1;D<=full;D++){
  const l=D&-D;const A=I[D]=I[D^l]&T[31-Math.clz32(l)];
  if(A&~D)continue;
  let b=D&~A, ok=true;
  for(let s=b;s;s&=s-1)if(I[D^(s&-s)]===A){ok=false;break;}
  if(!ok)continue;
  const a=pop(A),c=pop(b);if((out[a]??-1)<c){out[a]=c;ex[a]=[D,A];}
 }
 return {out,ex};
}
const expected=[[3,{"0":3,"1":1}],[5,{"0":3,"1":2,"2":0}],[7,{"0":3,"1":2}],[11,{"0":4,"1":2}],[13,{"0":4,"1":3,"2":2,"3":0}],[17,{"0":4,"1":4,"2":2,"3":0}],[19,{"0":5,"1":3}]];
for(const [p,want] of expected)if(JSON.stringify(frontier(p).out)!==JSON.stringify(want))throw Error('frontier '+p);
```
