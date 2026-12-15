# Modulo seven decodes centered cap-three prime cells at every depth

**Theorem.** For a positive-depth cone on consecutive prime half-gaps whose prime labels exceed 3, the ordered half-gaps modulo 7 and the full, untrimmed centered screen determine the exact apex if the screen certifies a cap of 3. Together with the real counterexamples for every modulus below 7 in the [earlier finite-depth result](https://github.com/eliottcassidy2000/math/blob/303441d12d7b262968d3558915418fe7b6f1a494/research/nemenyi_gilbreath_cap_three_residue_threshold_mod8_mod7_20261215.md), the least uniform modulus is 7. Only the mod-3 prime wheel is needed for the new all-depth argument. This does not supply a cap-three certification for the infinite prime wall.

## 1. The wheel leaves just three defect patterns

Use the circular lifting argument from the earlier result: singleton screens are trivial; a nonsingleton cap-three screen has raw gcd 1 and span at most 4. Distinct mod-7 lifts up to translation must use all three matched letters A,B,C, taking values (0,1,4) and (3,4,0). Their only possible common nonsingleton mask is {1,3}; in particular both apices must be odd.

For the first lift the letters are (0,1,1) modulo 3; for the second they are (0,1,0). A translate of a two-residue step alphabet mod 3 either gives (zero, one fixed direction), allowing at most one nonzero step on a walk avoiding a residue, or gives (+1,−1), in which case the steps must alternate to stay in the two allowed residues. The order of steps is the order of half-gaps. Multiplication by 2 does not change this avoidance property.

Because all three letters occur, the first lift forces either exactly one A or alternation between A and non-A. The second forces either exactly one B or alternation between B and non-B. Both alternations together forbid C: A and B either occupy disjoint parity classes and cover every slot or would coincide. Thus:

1. If B alternates and A occurs once, this is the B,C alternating word with one C replaced by A. The first lift has constant first-difference background 3 with the one or two adjacent exceptional edges taking value 1. After the second fold everything is even, so its apex at depth at least two is even.
2. If A alternates and B occurs once, use the second lift: the corresponding A,C background is 3 and the exceptional edges are 1. Again the second fold is all even.
3. Otherwise A and B each occur once. Subtract the background from each tape (also reflect about that background in the first lift, an isometry for first differences). The comparison becomes two zero-background tapes with spikes (4,3) and (3,4) in the same slots.

The minimum depth in these three-letter cases is two.

## 2. Dyadic lemma: when both pulses are active, consecutive spikes give 1

Use an infinite zero-padded line, evaluating a cell from its backward interval [j−t,j] at depth t, equivalently iterating the gate a_j←|a_j−a_(j−1)|. A source is *active* if its distance j−source is a nonnegative submask of t (equivalently its binary Pascal coefficient is odd). The two marked spikes have consecutive nonnegative integer heights x,y. **If both marked sources are active, the cell has height 1.**

Proof is strong induction on t, simultaneously for all spike separations and consecutive heights. Height pair 0,1 is immediate by Rule 90; t=0 cannot have both distinct sources active. Let M be the highest power of two at most t and r=t−M, so r<M. Put the two sources at 0 and d>0. At time M−1, every Pascal coefficient in a window is odd. A window containing a single source returns its height, since a single pulse is its amplitude times the binary Pascal row. A window containing both returns 1 by induction. A window containing neither returns 0.

- **d<M.** The time-(M−1) row is a run of x, then a run of 1, then a run of y, bracketed by zeros. Its time-M row is supported at 0,d,M,M+d, with heights x,x−1,y−1,y. Regard 0,M as copies of the first marked source and d,M+d as copies of the second. Any residual backward interval has width r<M, so it meets at most two of these positions; any two it can meet are neighboring positions, carry distinct sources, and have consecutive heights. If both original sources are active at t, Lucas factorization (or the polynomial factor 1+X^M) forces the two corresponding residual Pascal coefficients to be odd. Apply the induction hypothesis at r to those consecutive heights. This also works if one height is zero, keeping the mark at its prescribed position.
- **d>M.** The two single-pulse cones have not met at time M, and the row has the four copies at 0,M,d,M+d with heights x,x,y,y. A residual interval in which both sources are active must see the middle pair of heights x,y, since same-source copies are distance M apart. Use induction at r.
- **d=M.** At time M the two inner copies meet and make a single height |x−y|=1 at M; the outer copies at 0,2M have heights x,y. A residual interval with both source coefficients odd must read the common position M with odd coefficient. It cannot reach either outer pulse, and a lone pulse there gives 1.

This completes the induction. The finite checker below is an independent check, not a hypothesis of the lemma.

## 3. Apply the lemma to the candidate lifts

In the two-defect comparison, the odd apex in the first lift says the B spike (height 3) is active; the odd apex in the second says the A spike (height 3) is active. Their source positions are the same in the two lifts, so *both* sources are active in each. The dyadic lemma gives apex 1 in both. This finishes the mod-7 decoder proof.

The pair of perturbed constant tapes is not typically removed by more wheels: for any fixed length, choose a positive background M0 divisible by every prime up to the number of labels, and use defects (M0−4,M0−3) and (M0+3,M0+4). Relative half-gap residues match modulo 7. In either tape the cumulative offsets visit at most three residues at every prime dividing M0, and at most two at 3 since one deviation vanishes there. The two offset families are therefore admissible separately. This confirms why the dyadic identity, rather than searching for a stronger wheel, is the useful last step.

## Replay
```js
function check(n){
 let count=0,odd=0;
 for(let d=1;d<=n;d++){
  const A=new Uint8Array(n+d+2),B=new Uint8Array(n+d+2);
  A[n]=4;A[n+d]=3;B[n]=3;B[n+d]=4;
  for(let t=1;t<=n;t++){
   for(let i=n-t;i<=n+d;i++){let u=A[i]-A[i+1],v=B[i]-B[i+1];A[i]=u<0?-u:u;B[i]=v<0?-v:v;}
   for(let i=n+d-t;i<=n;i++){
    const a=A[i],b=B[i];count++;if((a&b&1)!==0){odd++;if(a!==1||b!==1)return {count,odd,d,t,first:n-i,a,b};}
   }
  }
 }return {n,count,odd};
}
console.log(check(256));
```
