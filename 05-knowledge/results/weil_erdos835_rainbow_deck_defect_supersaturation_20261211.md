# Erdős #835: arithmetic forces a positive fraction of defective decks

2026-12-11. [Erdős #835 on Conjectures.io](https://conjectures.io/problems/erdos835-erdos-835?mode=counterexample) asks for some \(k>2\) and a palette of \(k+1\) colors on the \(k\)-sets of \([2k]\) so that every \((k+1)\)-set has every color. The [formal target](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/835.lean) also presents it as optimal Johnson-graph coloring. [Ma–Tang's arithmetic obstruction](https://github.com/QuanyuTang/erdos-problem-835/blob/main/On_Problem_835.pdf) excludes composite \(k+1\). Here is a quantitative version for **every coloring**, with separate counts for nonrainbow decks and pairs of coincident colors.

Set \(q=k+1\). Fix \(2\le t\le k\), \(N=\binom{k+t}{t-1}\), \(r=N\bmod t\), \(0\le r<t\). In any set of \(k+t\) vertices consider its \(N\) decks (the size-\(k+1\) subsets). If \(r>0\), at least \(r\) decks are nonrainbow, and the total number of same-color pairs in the decks is at least
\[
 \frac{q\,r(t-r)}{t}.
\]
The corresponding fractions per deck in the whole \(2k\)-set are at least \(r/N\) and \(q r(t-r)/(tN)\), respectively. A same-color pair is counted just once globally, because its two \(k\)-sets have a unique union of size \(k+1\).

**Proof.** On the \(k+t\) vertices take complements. The colored objects are now \(t\)-sets, and each deck is the star of a \((t-1)\)-set. If color \(c\) occurs on \(e_c\) objects, its total incidence discrepancy against one occurrence per deck is \(D_c=t e_c-N\). All \(D_c\) are congruent to \(-r\) modulo \(t\), and their sum is zero. Thus there are both positive and negative values. One negative value forces at least \(r\) missing incidences for that color, each in a different deck.

If there are \(a\) negative colors, the total positive discrepancy is at least both \(ra\) and \((t-r)(q-a)\), and hence at least \(q r(t-r)/t\). The positive discrepancy is at most the sum, over all decks and colors, of surplus occurrences above one. A color appearing \(m\) times in a deck contributes \(\binom m2\ge(m-1)_+\) coincident pairs, so this is a lower bound on the claimed total. Double-counting \((k+t)\)-sets containing a given deck transfers both local bounds to the whole graph, since the number of these extensions is independent of the deck.

If \(q\) is composite and \(t\) is its least prime factor, \(k+t\equiv t-1\pmod t\), and \(\binom{k+t}{t-1}\equiv1\pmod t\) by the falling factorial formula modulo the prime \(t\). For **odd \(k\)** take \(t=2\): at least \(1/(k+2)\) of upper decks are defective, and the mean number of colliding pairs is at least \((k+1)/(2(k+2))\).

## The two odd-link bounds are individually sharp

On \(k+2=n\) vertices, \(k\) odd, complements turn the link into an edge coloring of odd \(K_n\) with \(n-1\) colors. One bad deck is achievable: properly 1-factor the even \(K_{n-1}\) with \(n-2\) colors, and use the final color on the whole star of the omitted vertex. All other vertices see every color.

For the collision bound, start on the \(n\) residues of \(\mathbb Z/n\mathbb Z\) with edge \(xy\) colored \((x+y)/2\). Each color is a matching with its own residue as the unique missed vertex. Eliminate one color, and recolor each edge of its matching with the old color of one of its endpoints. These new colors are distinct because the edges were disjoint. Each recolored edge creates exactly one coincidence, at its other endpoint. This attains \((n-1)/2\) coincident pairs. The two sharp local statements do not assert simultaneous equality or equality after gluing all links.

**Next test.** For a candidate with prime palette \(q\), every residue bound here is zero: \(\binom{k+t}{t-1}=\binom{q+t-1}{t-1}\) is \(1\) modulo \(q\), but it is divisible by \(t\), since \(qN=t\binom{k+t}{t}\) and \(\gcd(q,t)=1\). The research target is then compatibility of near-perfect link colorings on intersecting \((k+t)\)-sets, not another isolated divisibility test. For composite palettes, optimize the displayed bound over all \(t\) before trying such compatibility. Neither step settles the open question.

## Three archive draws

- [The AP rainbow deck audit](https://github.com/eliottcassidy2000/math/commit/080188e6cddcf8a193b49e965f7d0e449125e791) suggested counting defects rather than requiring zero of them. Here a \((k+t)\)-set has a forced number of bad decks even if the coloring is globally far from uniform.
- [Up/down replacement on p-state metagraphs](https://github.com/eliottcassidy2000/math/commit/68da27af1ed8df4abe3077374fd472dda96731eb) suggested reading upper deletion decks as lower stars after complement. In this setting it changes the local color incidence into an exact multiple of \(t\).
- [Erdős #66's difference-energy profile](https://github.com/eliottcassidy2000/math/commit/d842cb5bc3f320b83861a6aafd7a45698d937bdd) suggested separating the count of deficient positions from the size of an individual discrepancy. In the odd link the two sharp constructions above are genuinely different.

## Replay

Compare the local and global inequalities against random finite palettes, and verify the collision-sharp construction at several odd link sizes. There are 190 checks.

```javascript
const assert=x=>{if(!x)throw Error("rainbow bound")};
const choose=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a;};
const subsets=(n,k,i=0)=>k===0?[0]:n-i<k?[]:subsets(n,k,i+1).concat(subsets(n,k-1,i+1).map(S=>S|(1<<i)));
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function profile(n,k,Q,C){
  let B=0,M=0;
  for(const U of subsets(n,k+1)){
    const f=Array(Q).fill(0);
    for(let x=U;x;x&=x-1)f[C.get(U^(x&-x))]++;
    const m=f.reduce((s,a)=>s+a*(a-1)/2,0);B+=m>0;M+=m;
  }
  return [B,M];
}
let seed=835,checks=0;
const rnd=q=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>16)%q;
for(let k=3;k<=8;k++)for(let t=2;t<=k;t++){
  const n=k+t,Q=k+1,N=choose(n,t-1),r=N%t;
  if(!r)continue;
  for(let z=0;z<20;z++){
    const C=new Map(subsets(n,k).map(S=>[S,rnd(Q)])),[B,M]=profile(n,k,Q,C);
    assert(B>=r&&M*t>=Q*r*(t-r));checks++;
  }
  const n2=2*k,T=choose(n2,k+1);
  for(let z=0;z<3;z++){
    const C=new Map(subsets(n2,k).map(S=>[S,rnd(Q)])),[B,M]=profile(n2,k,Q,C);
    assert(B*N>=T*r&&M*N*t>=T*Q*r*(t-r));checks++;
  }
}
for(let n=5;n<=15;n+=2){
  const k=n-2,Q=n-1,E=subsets(n,2),C=new Map();
  for(const e of E){
    const [x,y]=Array.from({length:n},(_,i)=>i).filter(i=>e>>i&1);
    let c=((n+1)/2*(x+y))%n;
    if(c===n-1)c=x; // use the original hole at the smaller endpoint
    C.set(((1<<n)-1)^e,c);
  }
  const [B,M]=profile(n,k,Q,C);assert(M===Q/2);checks++;
}
assert(checks===190);
```
