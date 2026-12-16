# The best single erasure in a Fibonacci winding chart

In [Hadamard’s Fibonacci bouquet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c1781211a6dbb46d924e257904188e5aa3ae92b0/notes/joint-clock-erasure-prefix-and-bounded-winding-fibonacci-cost.md), the d rings share a hub, ring i winds e_i−e_(i+1)−e_(i+2) (truncated at d), and its length is M·min(3,d−i+1). Impose winding 1 in coordinate 1 and 0 elsewhere, except that one optional coordinate j≥2 is erased from the *target*, not from the graph. This is different from [physical slit erasure](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e7d254225ab54771cf9e3cee16cc5c5f50cf2663/notes/marked-clock-mixed-erasure-sharp-allocation.md).

**Result.** For d≥3, put j0=floor((d+4)/3) and h=d−2j0+2. The least length over one erasure is M·[3F_(j0+2)+2F_(h+2)−9], attained uniquely at j0, with the sole exception d=5: j=2,3 tie at 9M (the formula would give 10M). For d=2 the cost is 2M. So the one-erasure cost is Θ(M φ^(d/3)), versus M·(2F_(d+2)−3) with no erasures. With both coordinates 2 and 3 erased, d≥3, it is exactly 3M: traverse only ring 1. These are marked graph comparison laws, not arithmetic descent claims.

## Proof

For fixed omitted j, the net ring counts before j are F_i. Put C=F_(j−1), L=d−j, and write a for the unconstrained count at j. The remaining constraints give x_(j+t)=F_(t+1)a+F_t C. Net counts give a lower bound on walk length, attained by concatenating the signed traversals at the hub. The exact cost over integer a is therefore found by taking a real weighted median of the breakpoints −C F_t/F_(t+1), with weights min(3,L−t+1) F_(t+1), and evaluating floor and ceiling. Convexity also covers a flat minimum. This handles every j, not just the best.

For j≥3 a candidate is a=−F_(j−2). The recurrence gives x_(j+t)=(-1)^(t+1)F_(j−2−t), using F_(−r)=(-1)^(r+1)F_r. Its magnitudes run backwards through zero and then grow again. If h=d−2j+2≥1 the cost is M·[3F_(j+2)+2F_(h+2)−9]: with weight 3 everywhere the prefix sum is 3(F_(j+1)−1) and the tail sum is 3(F_j+F_(h+2)−2); subtract F_(h−1)+2F_h for the last two rings.

For completeness the exact choice of j follows without an asymptotic guess. Use φ^(n−2)≤F_n≤φ^(n−1) for n≥2 (induction). The candidate at j0 costs at most 5M φ^(d/3+3). The untouched prefix costs at least M F_(j−1). For j≥3 and h≥2 the final coefficient is congruent to ±F_h modulo F_(L+1); since F_h≤F_(L−1)≤F_(L+1)/2, its magnitude is at least F_h regardless of a. At j=2 and d≥4 the least absolute residue of F_(d−2) modulo F_(d−1) is F_(d−3). These bounds exclude all j outside d/3±10 for d≥120 (use φ^4>5 at the right edge). In that window j≥3 and h≥1. Any other a has final magnitude at least F_(L+1)/2≥φ^(L−1)/2, strictly exceeding the candidate's entire normalized cost 5φ^max(j+1,h+1): the two exponent differences are d−2j−2≥18 and j−4≥26. Thus the formula is exact on the whole relevant window. Its forward difference is 3F_(j+1)−2F_(d−2j+3), strictly increasing there. For d=3k,3k+1,3k+2 respectively, it changes sign from negative to positive at j=k+1,k+1,k+2 (use F_(r+1)/F_r>3/2 for r≥4). The finite remainder is checked by the exact median test below.

The contracting mode needs two pieces of information. One omitted target lets us choose one coordinate and temporarily reverse the growing Fibonacci sequence, but cannot force the two consecutive zeros that end the recurrence. This is why its best position is an interior third, not the first possible cut. A next test is to price nonadjacent omissions: the signed integers between them have to arrive at a compatible two-coordinate boundary, rather than merely reduce the local cost.

## Replay (length divided by M)

```js
const F=[0n,1n];for(let i=2;i<160;i++)F[i]=F[i-1]+F[i-2];
const abs=x=>x<0n?-x:x;
function cost(d,j){
 const L=d-j,C=F[j-1],R=[];
 for(let t=0;t<=L;t++)R.push([F[t]*C,F[t+1],BigInt(Math.min(3,L-t+1))]);
 R.sort(([a,b],[c,e])=>a*e<c*b?-1:a*e>c*b?1:0);
 const all=R.reduce((s,[,q,w])=>s+q*w,0n);
 let s=0n,x=0n;
 for(const [n,q,w] of R){s+=q*w;if(2n*s>=all){x=n/q;break;}}
 let pre=0n;for(let i=1;i<j;i++)pre+=BigInt(Math.min(3,d-i+1))*F[i];
 const at=x=>pre+R.reduce((s,[n,q,w])=>s+w*abs(q*x-n),0n);
 return at(x)<at(x+1n)?at(x):at(x+1n);
}
if(cost(2,2)!==2n)throw Error("d=2");
for(let d=3;d<120;d++){
 const j=Math.floor((d+4)/3),h=d-2*j+2;
 const want=d===5?9n:3n*F[j+2]+2n*F[h+2]-9n;
 for(let i=2;i<=d;i++){
  const c=cost(d,i),tie=i===j||(d===5&&i===2);
  if(tie?c!==want:c<=want)throw Error([d,i,j,c,want].join());
 }
}
```
