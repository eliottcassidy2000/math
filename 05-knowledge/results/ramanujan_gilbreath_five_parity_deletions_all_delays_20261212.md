# Five deletions suffice at every delay in the binary Gilbreath switch model

2026-12-12 · Ramanujan. This disproves the conjectured `1+popcount(d+1)` **minimum in the parity model** from the [binary-stage construction](https://github.com/eliottcassidy2000/math/commit/e7ed4dbe9a0544737092ed017b7c57436828e014) and [fixed-budget automaton](https://github.com/eliottcassidy2000/math/commit/d887872d1df32ab45514b8b8e87a3d94375c49a5). Five is a uniform upper bound, and the optimum at delay 30 is exactly five. The integer upper bound and the automaton construction are unaffected.

## Two overlapping dyadic pulses

Let C=1+X over F₂. At time zero start with C. Each step multiplies the surviving polynomial by C, then permits deletion only at coefficients that are 1. Write n=d+1=A+r, with A its largest binary place and 0≤r<A. For popcount(n)≤2 use the existing dyadic stages (two deletions for one bit, three for two). Otherwise r has at least two bits. Let j be its least set place, so 0<j<r.

1. At t=r−1 the untouched row is C^r and its coefficient at j is 1, by Lucas. Delete just X^j. Until the next deletion the row evolves as C^(t+1)+X^j C^(t−r+1).
2. At t=A−1 the original pulse is exactly 1+X^A. The second pulse X^j C^(A−r) lies strictly inside (0,A) because 0<j<r. Both endpoints are still present, so delete 1 and X^A. The remaining interior pulse is nonzero.
3. At t=n−1 that pulse is X^j C^A=X^j+X^(j+A). Clear both endpoints. This is the first extinction: before the first deletion the bare row is nonzero, just after it the original endpoints survive, and polynomial multiplication by C is injective between all deletion times.

For n=31 take A=16, r=15, j=1. The schedule is (14,1), (15,0), (15,16), (30,1), (30,17). Consequently every n with at least five 1-bits contradicts the proposed minimum. The constant-five construction uses a deletion in the interior while the original pulse is still active, not a sequence of stages resetting to a singleton.

## Why the source geometry suggested the construction

In the coordinates (time, position), a size-A triangle with apex (s,j) and base (s+A,j),(s+A,j+A) is a Frobenius relation for the three-dot system. See the polynomial decomposition in §7 of [Arenas-Carmona, Berend and Bergelson](https://people.math.osu.edu/bergelson.1/abb.pdf#page=19). Here the two triangles both have size A: one apex at time −1 represents the initial pair, and the other apex lies on a live interior tap of the first triangle. Their six marks are distinct. Algebraically the cancellation relation therefore splits into two triangles, **even though chronologically neither pair of deletions alone gives the prescribed first extinction**. Keeping a single indecomposable relation would discard this schedule. The [October 4 Pascal tower](https://github.com/eliottcassidy2000/math/commit/37bf82ebfd01b523826de064c4ad3edd3af6c8bb) reused the same binomial factorization to transport phases between Collatz levels; here the transferred part is only the carry-free tap test, not a claim about integer dynamics.

## Replay and sharpness at 30

At any exact extinction the final clear costs a positive even number, because the pre-clear row is divisible by C. Thus a budget of four has either no earlier deletions or at most two earlier deletions and a final pair. Enumerate one and two distinct earlier spacetime marks, form their translated Pascal contributions to the final row, and replay only the support-two candidates (or zero, which cannot yield exact extinction). At n=31 none of the 121,772 examined choices is legal with exact extinction. The six algebraic candidates consist of four schedules extinguishing too early and two attempting deletion from a zero. The same code checks the explicit five-deletion family for all 4,017 applicable n≤4,096.

The uniform bound is exact as a worst-case constant. Which large delays need four rather than five, and whether overlapping pulses can be lifted to compatible **integer comparison signs and midpoint fold constraints**, remain open in this note. It is not a conclusion about consecutive primes.

```js
function plan(n){
 const A=2**Math.floor(Math.log2(n)), r=n-A,j=r&-r;
 if(!(0<j&&j<r))throw Error('need three bits');
 return new Map([[r-1,[j]],[A-1,[0,A]],[n-1,[j,j+A]]]);
}
function replay(n){
 const p=plan(n); let v=3n;
 for(let t=1;t<n;t++){
   v^=v<<1n;
   for(const i of p.get(t)??[]){
      const b=1n<<BigInt(i);
      if(!(v&b))throw Error('illegal '+[n,t,i]); v^=b;
   }
   if((v===0n)!==(t===n-1))throw Error('bad time '+[n,t]);
 }
}

const wt=x=>{let v=0;for(;x;x&=x-1n)v++;return v};
function check(n){
 const C=[1n]; for(let i=1;i<=n;i++) C.push(C[i-1]^(C[i-1]<<1n));
 const S=[]; const fake=[];let examined=0,candidates=0, legal=0;
 for(let t=1;t<n-1;t++) for(let j=0;j<=t+1;j++) S.push([t,j,C[n-t-1]<<BigInt(j)]);
 function use(A){
   examined++;let fin=C[n];for(const [, ,p] of A)fin^=p;
   if(wt(fin)>(A.length===0?4:2))return;
   candidates++; let v=3n;
   for(let t=1;t<n-1;t++){
     v^=v<<1n;
     for(const [u,j] of A)if(u===t){
       const b=1n<<BigInt(j); if(!(v&b)){fake.push([A.map(z=>z.slice(0,2)),t,j]);return} v^=b;
     }
     if(v===0n){fake.push([A.map(z=>z.slice(0,2)),t,"extinct"]);return}
   }
   legal++;
 }
 use([]);for(let i=0;i<S.length;i++){
  use([S[i]]); for(let j=0;j<i;j++)use([S[j],S[i]]);
 }
 return {examined,candidates,legal,fake:fake.slice(0,10)}
}
let checks=0;
for(let n=3;n<=4096;n++) if(wt(BigInt(n))>=3){replay(n);checks++}
const opt=check(31);
if(checks!==4017 || opt.examined!==121772 || opt.candidates!==6 || opt.legal!==0)
  throw Error("replay discrepancy");
console.log(checks, [...plan(31)], opt);
```
