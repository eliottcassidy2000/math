# Erdős #340: localizing duplicate Sidon witnesses and testing cubic saturation

**Proved identities and necessary conditions.** The raw equal-three-sum energy does not measure the witnesses lost below a greedy cutoff. An exact order filter recovers the local pair counts. Separately, a prefix nearly saturating the classical cubic bound would have to put nearly all its marks below half its final value, with an explicit terminal-layer bound. Neither result improves the growth exponent or excludes the cubic coefficient.

The target is the growth of the greedy Sidon sequence, [Erdős #340 on Conjectures.io](https://conjectures.io/problems/erdos340-erdos-340?mode=counterexample). Start \(a_1=1\), allow repeated terms in the Sidon prohibition, and write \(N=a_n\). For the bound \(a_n\le n^3/6+O(n^2)\), see [Cheng's account of Jia's result](https://doi.org/10.1016/j.jnt.2024.07.010). The [earlier parity and profile budget](https://github.com/eliottcassidy2000/math/commit/7ff3bd9e43eb58afff19e1431078d8636c383c61) obtains constraints on the parity distribution and on limits of \(a_n/n^3\).

## 1. The exact order filter

For any finite Sidon set \(A\), a forward witness for \(x\) is a triple \((a;b,c)\) with \(a<b\le c<x\) and \(x=b+c-a\). Let \(r_x\) count these witnesses using \(A\). For a cutoff \(N\), consider unordered pairs of distinct nondecreasing three-multisets \(P,Q\) in \(A\), of the same sum \(S\). They have disjoint supports, since canceling any shared value would give a forbidden equality of pair sums. Orient them so that \(p=\min P<\min Q\), and let \(p_2\) be the second entry of \(P\), counting multiplicity.

For this pair, count **each distinct value** \(q\) in \(Q\) with
\[
q<p_2,\qquad S-p-q\le N.
\]
It contributes one unordered duplicate-witness pair at \(x=S-p-q\). This is a bijection over all pairs and cutoffs, so it recovers \(\binom{r_x}{2}\) at every \(x\le N\).

For the forward map, move the two negative entries to opposite sides: witnesses \((a;b,c)\), \((a';b',c')\) give \(P=\{b,c,a'\}\), \(Q=\{b',c',a\}\). The multisets cannot be identical for distinct witnesses: if \(a=a'\) the positive pair is forced, while if \(a<a'\), the entry \(a\) is absent on the other side. Orient so \(P\) has the lowest mark overall. It must be the negative selected from \(P\); otherwise that mark remains among the positives of the witness with negative from \(Q\), which is too large. The negative \(q\in Q\) must precede the other two entries of \(P\), exactly the order test above; the two entries of \(Q\) remaining after \(q\) automatically exceed \(p\). Conversely remove \(p,q\) and pair each with the remaining positives from the opposite multiset. The cutoff and all forward inequalities hold, and sorting the positive pairs removes permutation ambiguity.

Hence a same-sum pair contributes zero unless the first two marks of its combined multiset lie on opposite sides. Even among such pairs, the number of choices can vary and some targets overshoot. For example the Sidon sets \(\{1,2,4,9,18\}\) and \(\{1,2,5,7,18\}\) have the same four raw same-three-sum pairs and ten overshooting forward witnesses, but yield respectively zero and two duplicate-witness pairs below 18.

## 2. A forest at each target

Draw each witness as an arrow from its negative mark to each distinct positive mark. A vertex is negative at most once, by uniqueness of pair sums. It is positive at most once: holding a positive mark \(b\) fixed forces the difference of the other positive and the negative to be \(x-b\), and all positive Sidon differences are distinct. Arrows go to larger marks. Thus the graph is a forest oriented away from its roots. If \(d_x\) witnesses repeat their positive mark and \(c_x\) is the number of components, its used-mark count is exactly \(2r_x-d_x+c_x\).

In deficit coordinates \(x-a\), every binary split conserves the weight of its parent; a unary split carries a multiplicity of two. This gives both a mark budget and a conserved tree weight. In particular, with \(m_x\) available marks below \(x\), \(r_x\le\lfloor(m_x+d_x-1)/2\rfloor\) for any represented target. Pair collisions alone are not lost witnesses: the loss at a represented \(x\) is \(r_x-1\). For any upper bound \(R_x\ge r_x\), this is at least \(2\binom{r_x}{2}/R_x\).

For the greedy prefix all integers below \(a_n\) not in the set are covered. With \(O_n\) the overshooting witnesses and \(D_n\) the total budget deficit, we have
\[
D_n=n+\binom{n+1}{3}-a_n=O_n+\sum_{x\le a_n,\ r_x>0}(r_x-1).
\]

## 3. Saturation has a thin terminal layer

For \(0<\delta<1/2\), let \(k\) count marks at most \(\delta a_n\) and let \(h\) count marks strictly greater than \((1/2+\delta)a_n\). Taking one low mark as negative and any unordered pair of high marks, allowing a repeated high mark, always overshoots. Thus the finite bounds are
\[
  D_n\ge k\binom{h+1}{2},\qquad
  \lfloor\delta a_n\rfloor\le k+\binom{k+1}{3}.
\]
The second bound follows because every integer at most \(\lfloor\delta a_n\rfloor\) is either a mark or blocked by an earlier witness drawn entirely from those \(k\) marks. In particular, when \(a_n\ge n^3/12\) and \(\delta a_n\ge2\), \(k\ge(\delta n^3/24)^{1/3}\). Set \(\epsilon=(D_n+n^2)/n^3\). For sufficiently small \(\epsilon\), put \(\delta=\epsilon^{3/7}\). Then
\[
 h/n \ \le\ \sqrt{2}\,24^{1/6}\epsilon^{3/7}.
\]
Indeed \(h^2 k/2\le D_n\) and \(\epsilon^{1/2}\delta^{-1/6}=\epsilon^{3/7}\). Along any prefixes approaching the \(1/6\) coefficient, all but \(o(n)\) marks lie below \((1/2+o(1))a_n\). Thus saturation needs a near-doubling over a vanishing fraction of the last indices, not just a low earlier liminf. This condition does not rule out such a terminal layer.

## 4. Exact finite control

The first four tested prefixes give:

| \(n\) | \(a_n\) | Overshoots | Lost to duplicates inside | Duplicate pairs inside | Raw same-three-sum pairs |
|---:|---:|---:|---:|---:|---:|
| 20 | 475 | 401 | 474 | 644 | 906 |
| 40 | 2,780 | 2,803 | 5,117 | 9,193 | 10,614 |
| 80 | 15,688 | 22,954 | 46,758 | 113,202 | 122,349 |
| 120 | 44,879 | 72,341 | 170,880 | 488,858 | 503,591 |

The counts validate the order filter at each individual integer, not just after summing. A useful next proof obligation is either to bound the terminal layer from the greedy update itself or to force extensive *within-cutoff surplus* from filtered collisions, with control of the forest sizes. The table does not supply an asymptotic estimate.

~~~js
const A=[], blocked=new Set();
for(let t=1;A.length<120;t++){
 if(blocked.has(t)) continue;
 A.push(t);
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)blocked.add(t+A[j]-A[i]);
}
function check(A){
 const N=A.at(-1), n=A.length, counts=new Map(), sums=new Map();
 let lost=0;
 for(let i=0;i<n;i++)for(let j=i;j<n;j++)for(let k=j;k<n;k++){
  const S=A[i]+A[j]+A[k], x=A[j]+A[k]-A[i];
  if(!sums.has(S))sums.set(S,[]);
  sums.get(S).push([A[i],A[j],A[k]]);
  if(i===j)continue;
  if(x>N){++lost;continue;}
  if(!counts.has(x))counts.set(x,[]);
  counts.get(x).push([A[i],A[j],A[k]]);
 }
 const M=new Map(); let raw=0,visible=0;
 const bump=x=>M.set(x,(M.get(x)??0)+1);
 for(const [S,L] of sums)for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
  ++raw; let P=L[i],Q=L[j];if(P[0]>Q[0])[P,Q]=[Q,P];
  if(P.some(a=>Q.includes(a)))throw Error('shared mark at equal sum');
  let used=false;
  for(const q of new Set(Q))if(q<P[1]&&S-P[0]-q<=N){bump(S-P[0]-q);used=true;}
  visible+= +used;
 }
 let pairs=0, surplus=0, max=0;
 for(const [x,L] of counts){
  const r=L.length,b=r*(r-1)/2;
  if((M.get(x)??0)!==b)throw Error('wrong filtered collision count');
  M.delete(x);pairs+=b;surplus+=r-1;max=Math.max(max,r);
  const V=new Set(), out=new Map(), inDeg=new Set();let d=0;
  for(const [a,b,c] of L){
    if(out.has(a))throw Error('repeated negative');
    out.set(a,1); if(b===c)++d;
    for(const t of new Set([b,c])){
     if(inDeg.has(t)||a>=t)throw Error('not a rooted forest');
     inDeg.add(t);
    }
    V.add(a);V.add(b);V.add(c);
  }
  const roots=[...V].filter(v=>!inDeg.has(v)).length;
  if(V.size!==2*r-d+roots)throw Error('wrong incidence ledger');
 }
 if(M.size||counts.size!==N-n)throw Error('greedy coverage');
 if(n*(n*n-1)/6!==lost+surplus+(N-n))throw Error('wrong total loss');
 return [n,N,lost,surplus,pairs,raw,visible,max];
}
console.log([20,40,80,120].map(n=>check(A.slice(0,n))));
~~~
