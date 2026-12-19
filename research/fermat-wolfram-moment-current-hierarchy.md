# Successive spatial moments peel successive local currents

December 19, 2026. This extends the [one-step weight classification](https://github.com/eliottcassidy2000/math/blob/089e82f306b58625b83e2c5e890676d107e7c133/research/fermat-wolfram-all-rule-weight-flux-classes.md). For finite perturbation tests on a common input, **mass and first moment distinguish every elementary Boolean rule** with a given blank output. They also distinguish all radius-two Boolean rules; radius three is the first where those two moments can miss a genuine difference. At radius three, adding the second moment is sufficient. The tests quantify over every finite input, not the fixed orbit of the Rule 30 prize.

## Exact current hierarchy

Use windows of length n starting at i, quiescent local differences D on such windows, and signed binomial moments M_j(D,x)=sum_i binom(i,j) D(x_i,...,x_(i+n−1)). These are finite sums. Switching from window start to its center only changes the moment coordinates by an invertible triangular transform. For 0≤k<n, all the identities M_0=...=M_k=0 on every finite input hold **iff** D is (S−1)^(k+1)J for a normalized integer potential J on windows of length n−k−1 (integer-valued D assumed). Here S advances the window one site and normalized means J vanishes on the all-zero word. The potential is unique.

For k=0, use the binary de Bruijn graph on length-(n−1) states. Each n-letter word is its edge, from prefix to suffix, with weight D. A walk from the zero state back to itself spells a finite tape with zero padding. Its edge sum is zero. Every vertex can reach and be reached from zero. Therefore the edge sum along any path from zero to a vertex is independent of path, by concatenating a common return path. Take that sum for J. Then D is exactly the edge gradient. Conversely gradients telescope. This is the local-current idea underlying [Hattori–Takesue's additive conservation law](https://www.sciencedirect.com/science/article/abs/pii/0167278991901508).

Now use summation by parts:
```
M_j((S−1)J,x) = -sum_i binom(i−1,j−1) J_i    (j ≥ 1).
```
The polynomial binom(i−1,j−1) is binom(i,j−1) plus terms of lower degree. Inducting on the moments, the first k such identities say exactly that J has moments zero through k−1, and hence reduce its window one more site at a time. Each normalized integration is unique because the graph is connected. For a signed current on a whole interval, a comparison forgets only these shorter potentials at its boundary.

## Boolean rigidity at radii 1, 2, 3

A difference of two Boolean tables is always in {−1,0,1}, and conversely every such signed table is the difference of its positive and negative indicators. For a nonzero difference between Boolean rules to be invisible to all moments through degree k, the normalized integer J above must have a nonzero but ternary-valued (k+1)-fold difference.

- n=3 and n=5: at k=1 the potential has length 1 and 3 respectively, and the only feasible potential is zero.
- n=7: at k=2 the potential has length 4, again only zero is feasible. But at k=1 use a marker M for the unbordered word 0011. Occurrences are at least four sites apart. Set J=M+SM (length five), so its ones occur in adjacent pairs separated by at least two zeros. Then (S−1)^2 J is ternary-valued and nonzero: two isolated opposite jumps cannot overlap. Its positive and negative indicators give two radius-three rules agreeing on mass and first moment for every finite input. Thus the k=2 cutoff is sharp. In radii one and two the weight-only cutoff fails already for opposite shifts.

The small exact enumeration below does not guess a bound on values of J. Number its m-bit states as nonnegative integers. For a state i, the padded window with number i has the other successive states i>>1,...,i>>p (in reverse window order). Since every such predecessor is smaller than i for i>0, the single constraint from this padded window leaves exactly three possible integers for J(i). Assign in increasing order and assert every other constraint as soon as its largest required index is assigned. This exhausts all normalized integer potentials. The numbers of visited branching states are 1, 47 and 599 for the three comparisons above. The sign convention in the replay reverses the finite difference, which leaves the ternary condition unchanged.

The obstruction persists at higher radii: for any p≥1 use an unbordered marker of length 2^p, e.g. 0^(2^p−1)1, and form D=product over j=0,...,p−1 of (S^(2^j)−1)M. Within an occurrence the 2^p offsets are distinct by binary expansion, and separate occurrences cannot overlap those offsets. Hence D is ternary, nonzero, has p factors of S−1, and fits a window of length 2^(p+1)−1. Its two indicator rules agree up to moment degree p−1 at radius 2^p−1. This supplies explicit invisible comparisons without claiming the general minimal radius.

For the earlier public single-impulse controls 186 and 206, the mass t+1 matches but the first moments are 0 and −t(t+1)/2. The hierarchy explains why moment marks are stronger than row weight, not why a finite list along the actual Rule 30 orbit would force its center.

```js
function potentials(m,k,limit=2){
 const M=1<<m, mask=M-1, q=[1], group=Array.from({length:M},()=>[]);
 for(let j=0;j<k;j++){q.push(0);for(let i=j+1;i;i--)q[i]-=q[i-1];}
 for(let x=0;x<1<<(m+k);x++){
  const b=new Map();for(let j=0;j<=k;j++){const i=x>>j&mask;b.set(i,(b.get(i)||0)+q[j]);}
  const u=[...b.entries()].filter(([i,c])=>c&&i); if(u.length)group[Math.max(...u.map(y=>y[0]))].push(u);
 }
 const a=new Int16Array(M),rec=[];let calls=0;
 function go(i){
  if(rec.length===limit)return;
  if(i===M){rec.push([...a]);return;}
  calls++;
  const local=q.slice(1).reduce((s,x,j)=>s+x*a[i>>(j+1)],0);
  for(const d of [0,1,-1]){a[i]=d-local;
   if(group[i].every(v=>Math.abs(v.reduce((s,[x,j])=>s+j*a[x],0))<=1))go(i+1);
  }
 }
 go(1);return {calls,rec};
}
for(const [m,p,expected] of [[1,2,1],[3,2,47],[4,3,599]]){
 const z=potentials(m,p);
 if(z.rec.length!==1||z.rec[0].some(Boolean)||z.calls!==expected)throw Error("nonzero potential");
 console.log(m,p,z.calls);
}
```
