# Zsigmondy in both directions: from prime clocks to marked paths and back

December 8, 2026. Proofs, finite certificates, and a precise non-implication for the Chan–Pak spectrum.

Starting points: [the December 1 six-arc and primitive-prime atlas](https://github.com/eliottcassidy2000/math/blob/835b13ac764e68c624fcfab9c695938fb20861c8/05-knowledge/results/zsigmondy_quartic_tetrahedral_63_20261201/README.md), [the six-slot signed path bijections](https://github.com/eliottcassidy2000/math/blob/0a32dff4df9f15d172daff7b708d64a62ace7bf2/05-knowledge/results/chanpak_six_slots_and_63_signed_path_bijections_20261208.md), and [Zsigmondy's original paper](https://zenodo.org/records/2131326). The distinction to enforce is **a new prime, a new clock phase, a new marked path, and a new attainable height are four different predicates**.

## 1. A two-way clock dictionary, with a sharp blind spot

Let \(M=2^n-1\). A length-\(n\) binary word read as an integer converts cyclic rotation into doubling mod \(M\). Use all words except the all-one word for a bijection to the residues (the all-one and all-zero words would otherwise coincide). Any nonconstant word of exact period \(n\) corresponds to a residue \(x\) with
\[
  \operatorname{ord}_{M/\gcd(x,M)}(2)=n.
\]
The converse is the same construction read backwards. More intrinsically, the orbit of \(x\) is a CRT product of local prime-power coordinates with a **common** doubling step; its period is the least common multiple of the local periods. A prime \(p\) is genuinely fresh at \(n\) iff \(\operatorname{ord}_p(2)=n\). If it is present, a unit starting phase mod \(p\) traces the same abstract \(n\)-cycle. Taking a primitive element \(g\in\mathbb F_{2^n}\) gives a second exact dictionary \(x\leftrightarrow g^x\), taking doubling to Frobenius and exact period to exact field degree.

**Collective detector theorem.** Put \(Q=\prod_{\operatorname{ord}_p(2)=n}p^{v_p(M)}\) and \(B=M/Q\). Call a word invisible to fresh-prime channels if its residue is zero modulo every component of \(Q\). For \(n\ge2\), the fresh-prime channels collectively detect **every** exact-\(n\) word if and only if \(n\) is a prime power.

* Every proper period \(d\mid n\) has \(2^d-1\mid B\), since no prime of order \(n\) divides it.
* If \(n=\ell^a\), all proper divisors of \(n\) divide \(n/\ell\). No prime of \(M\) equals \(\ell\) (otherwise \(\operatorname{ord}_\ell(2)\mid \gcd(n,\ell-1)=1\)). If \(p\mid B\), its order divides \(n/\ell\), and lifting from \(p\) to \(p^e\) multiplies the order by a power of \(p\), which cannot supply the missing \(\ell\). So \(\operatorname{ord}_B(2)\mid n/\ell\).
* If \(n\) has at least two different prime factors, the proper divisors \(n/\ell\) have least common multiple \(n\). Each has a full clock modulo \(2^{n/\ell}-1\) inside \(B\). Thus \(\operatorname{ord}_B(2)=n\), and \(x=Q\) is one explicit invisible word of period \(n\). This holds at **every** mixed length, not just at the Zsigmondy exception.

If \(A(n)=\sum_{d\mid n}\mu(n/d)2^d\), the exact number of invisible words is \(A(n)-(M-B)\), and the number of invisible necklaces is this divided by \(n\). Reason: each of the \(M-B\) residues with nonzero fresh coordinate has exact period \(n\). Use the full \(p\)-power component here; reducing to \(p\) alone can additionally lose a nonzero multiple of \(p\).

| \(n\) | Fresh component \(Q\) | Inherited \(B\) | Exact words | Invisible words | Invisible necklaces |
|---:|---:|---:|---:|---:|---:|
| 6 | 1 | 63 | 54 | 54 | 9 |
| 7 | 127 | 1 | 126 | 0 | 0 |
| 12 | 13 | 315 | 4,020 | 240 | 20 |
| 18 | 19 | 13,797 | 261,576 | 13,230 | 735 |

At six the nine necklaces split as one seen by the modulus **9** alone, two with reduced modulus **21**, and six with reduced modulus **63**. All return at six, though no odd prime has order six. The six unit necklaces require both clock layers if one keeps the full residue; their common period alone can already be read modulo nine. At eighteen, the inherited clock is \(27\cdot511\). Its exact-period states split into \(26\cdot504+18\cdot7=13{,}230\): over \(511\), the 504 exact-nine states can pair with every nonzero coordinate mod27; the seven remaining states need an exact-eighteen mod27 coordinate. The number also equals the [base-11 extended digit-scanner group size](https://github.com/eliottcassidy2000/math/blob/b2d32ed792778fbb5029332ded2d14eef1b522d2/05-knowledge/results/base11_fifth_power_tate_golden_105_20261208.md). It is not an equivariant identification with the positional scanner action (order six). This is an example where matching the size is a useful invitation and matching the action is a separate test.

## 2. Physical forward and reverse readings on tournaments

**All binary words are genuine path choices.** Take a transitive order on \(n+2\) vertices and reverse just the arc from first to last. One Hamiltonian path keeps the original spine. Every other one traverses last-to-first; it is uniquely
\[
   S^\uparrow,\ \mathrm{last},\ \mathrm{first},\ (I\setminus S)^\uparrow,
\]
where \(I\) is the \(n\)-site interior. Thus \(H=2^n+1\), and a test of whether a site lies before the long reversed arc reads exactly one bit. Rotation of the assignments is a physical rerouting of paths. As the block grows, the all-spine path is the fixed singleton, so \(H\mapsto2H-1\) has the promised bijection. The two constant words are genuine distinct paths; arithmetic identifies them, so designate and remove the all-one path when reading the residue clock. This is a direct tournament lift, not just a labelling by count.

**The 63-path board admits six adaptive, but not six fixed, pair comparisons.** Use outgoing masks \(R=(158,60,24,16,32,77,159,62)\), with vertices 0 through 7. A comparison asks which vertex of a named pair occurs first in the path, not the direction of that tournament arc. The exact hitting-set replay below excludes every set of six static comparisons; seven suffice, for instance \(05,15,24,25,34,56,57\). For adaptive comparisons, start with \(0\prec4\), splitting \(31:32\); recursively pick a pair whose branches fit the remaining depth. The deterministic replay in ascending pair order yields all six-bit answers except **100111** (earlier vertex is yes=1, an early singleton is padded by zero). Every prefix of length at most five is present. Since \(2^5<63\), the adaptive depth six is minimal.

Read answers forward along a Hamiltonian path; decode backwards down the same tree. Complement the necessary coordinates to send the missing word to all-ones for residue rotation, or to zero for the nonzero-mask chart. The previous marked \(63\to127\) path bijection then transports the code to both physical copies of the 63 paths; the extra broken-deletion path is the singleton. There is also a natural split by the two-run slots: all four forbidden corners are on the same side, so the intact side has 63 paths and the damaged side has \(59+5=64\). This is stronger than a bare 63+64 division: the four missing copies have named repairs. The clock acts on the decoded paths, not by a relabelling of tournament vertices.

**Compatible opposite-edge geometry.** In the field chart choose an \(\mathbb F_2\)-normal element \(\beta\) of \(\mathbb F_8\) and let \(\omega\in\mathbb F_4\setminus\mathbb F_2\). The six products \((\omega\beta)^{2^i}\) are a binary basis of \(\mathbb F_{64}\); the three \(\beta\)-conjugates form an \(\mathbb F_4\)-basis, and \(\omega,\omega^2\) form a binary basis of \(\mathbb F_4\). Pair positions \(i,i+3\) as the opposite edges of the tetrahedron. Now Frobenius **rotates the six edge slots**, whereas the \(21\) projective directions are the orbits under scalar multiplication by \(\omega\). These operations are distinct; Frobenius squares commute with scalar phase, and Frobenius itself conjugates the two nontrivial scalar phases. Its cube swaps all opposite edges, taking a star to a triangle, so it cannot be obtained by a vertex relabelling. This is why a marked clock on a tournament can be real without being an automorphism of the tournament.

**The \(8\times8\) picture now acts on actual paths.** After normalizing the missing word to zero, read the first and last three bits as row and column. The cube of six-slot rotation is matrix transpose. Hence the 63 old paths, and each of their two marked copies, split into seven diagonal fixed paths and 56 off-diagonal paths in 28 exchanged pairs. The seven diagonal paths are \(\mathbb F_8^\times\) in the field chart; the other 56 are the 54 degree-six elements and two nontrivial degree-two elements. Add the genuine exceptional path on the larger sheet to fill the missing corner, and the count becomes eight diagonal and 56 off-diagonal. This provides a concrete 56-slot alphabet, not a degree-57 Moore completion.

**A limit on a single reusable negative-offset template.** For any tournament and one vertex replaced by a transitive block of \(k\) sites, let \(a_r\) count exterior path skeletons visiting the block exactly \(r\) times. Then
\[
  H_k=\sum_{r\ge1}a_r\,r!\,{k\brace r}.
\]
Each ordered run gets a nonempty class of sites. In particular, \(H_k=c2^k-1\) for all \(k\ge1\) forces \(a_2=c,\ a_1=2c-1\), and no \(r\ge3\) (compare largest exponential growth rates). If other strong components carry path-count product \(K\), then \(K\mid H_2-2H_1=1\); all other components are singletons. For \(c=8\) or \(16\), Busch's strong-tournament bound therefore restricts the marked strong component to at most six or seven vertices, respectively. Exhaustion on fixed-spine presentations, **testing all marks and not assuming a one-gate cut**, finds no match. At total 15 there are 8 and 46 presentations on orders five and six, none with a marked duplication yielding 31; at total 31 there are 62 and 186 on orders six and seven, none with duplication yielding 63. For \(c=32\), the earlier census gives only the strong cores \(R\) and its converse at height 63. The eight actual marked duplications of \(R\) have heights \(139,123,115,115,165,539,139,123\); none is 127, and reversing arrows preserves the list. Together with the missing 7 for \(c=1,2,4\), this shows that a single template \(2^a2^k-1\) cannot start at any of \(1,3,7,15,31,63\). It must start at least at 127, if one exists. This is not a nonexistence statement for the heights themselves. The prior \(63\to127\) insertion adds a vertex with different contacts, rather than duplicating a port.

## 3. Two clocks for 7, 21, 63, and one at 19

Write \(Q_F=\begin{pmatrix}1&1\\1&0\end{pmatrix}\) for the Fibonacci step. Its period from the marked consecutive pair \((1,0)\) equals its matrix order: that vector and its image are a basis. The period mod \(7\) is 16, and mod \(3^s\) is \(8\cdot3^{s-1}\): \(Q_F^8-I=3\begin{pmatrix}11&7\\7&4\end{pmatrix}\) has exact valuation one and each cubing lifts one digit. Likewise \(\operatorname{ord}_{3^s}(2)=2\cdot3^{s-1}\). CRT now gives:

| Modulus | Doubling period | Fibonacci pair period | Joint marked period |
|---:|---:|---:|---:|
| 7 | 3 | 16 | 48 |
| 21 | 6 | 16 | 48 |
| 63 | 6 | 48 | 48 |
| 189 | 18 | 144 | 144 |

So \(7\to21\) grows the doubling clock, \(21\to63\) grows the Fibonacci clock, but **one joint 48-cycle projects bijectively through all three levels**. The next lift genuinely triples it. This uses the same action and marked starting point in both directions; it is not multiplication of tournament counts.

The eighteenth layer makes an even closer golden contact. \(\Phi_{18}(2)=57=3\cdot19\). The 3 is inherited and grows the local clock from 9 to 27; 19 is fresh. Also \(F_{18}=8\cdot17\cdot19\), with 17 inherited from \(F_9\) and 19 first appearing at 18. Modulo 19 take \(\varphi=5\); then the *signed* golden ratio of the two Fibonacci roots is \(-\varphi^2=13=2^5\). It has order 18; the unsigned \(\varphi^2=2^{14}\) has order 9. The map that powers the doubling phase by five therefore identifies the full signed golden clock, and dropping the sign folds it. At 37 this match ends: doubling has order 36 but the golden root ratio has order 19 (first Fibonacci zero), and at 127 the orders are 7 and 128. Nothing about periods alone makes those actions equivalent.

## 4. Reuse the dictionary on legal Collatz words

Write a prescribed shortcut Collatz block as \(W(x)=(Ax+B)/C\), with \(A=3^r\) for \(r\) odd steps and \(C=2^q\) for its \(q\) shortcuts. Then \(D=(A-C)x+B\) obeys \(D(W(x))=(A/C)D(x)\). If \(r>0\), Zsigmondy supplies an odd prime of exact order \(n\) for \(A/C\) for every \(n\ge2\): the exceptional exponent six for the coprime pair \(2,1\) is impossible, and \(A+C\) is odd. For each finite number of repeats the prescribed shortcut parity word fixes one residue modulo a power of two. CRT imposes the additional condition \(D\ne0\bmod p\) for the fresh prime \(p\) (its order is not one). This gives genuine integer segments whose marked reductions first return after the intended number of laps. It does not make a real periodic orbit or give a Collatz stopping rule.

Example: three consecutive odd shortcuts give \(W(x)=(27x+19)/8\), centered at \(-1\). For two laps the fresh primes are the twin pair \(5,7\) from \(27+8\). For six laps the fresh factor is the prime \(27^2-27\cdot8+8^2=577\). The smallest positive legal six-lap start is \(8^6-1=262143=2^{18}-1\). During the six laps the centered integer travels along \(x_i+1=27^i8^{6-i}\), first returning mod 577 after six laps even as its true value grows to \(27^6-1\). This links the inherited eighteenth dyadic layer to an actual legal eighteen-shortcut word and a fresh six-lap prime, not just to a shared numeral. No fixed positive integer can keep that plus word legal forever.

The mirrored \(3x-1\) block has the same multiplier, fixed point \(+1\), and the same primitive detectors. Apart from its fixed point, the smallest \(L\)-lap starts on the two sides are \(8^L-1\) and \(8^L+1\). At every step \(i\) the two signed histories are centered at \(27^i8^{L-i}\) with distance one. At \(L=2\) they start at **63 and 65**, the old two sides of the 64 board, and at \(L=6\) they start on either side of \(2^{18}\). One and only one side is divisible by 3, and its valuation is \(2+v_3(L)\), by LTE applied to \(8\equiv-1\bmod3\). These are exact signed partners, but never a twin-prime pair. Numbers on the rails and the new primes detecting their returns are different objects.

For the two *tournament-height* maps, set \(j=(m-1)/2\); they read \(j\mapsto2j\) and \(j\mapsto2j+1\). A prescribed \(q\)-bit block has map \(j\mapsto2^q j+b\); the centered coordinate \(D=(2^q-1)j+b\) scales by \(2^q\). For every block of length \(q\ge2\), all periods \(n\ge2\) have a fresh-prime detector for nonzero starting coordinates mod that prime. At a prescribed nonzero integer \(D\) that is divisible by the fresh prime, lift to \(p^{v_p(D)+1}\) for that reading. This is an arithmetic detector for the *word*, not a method of finding a tournament that can execute it.

The proof target this suggests is exact: a finite collection of marked witness types, stable under the two moves or proved legal handoffs, covering both children of the initial odd heights \(23,25,\ldots,43\) would inductively cover every higher odd height. Binary arithmetic gives the reverse parent and all addresses; the tournament side must still furnish the legal marks. [Chan–Pak's conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is not proved here.

## 5. A finite metagraph cannot recognize which lengths have inherited returns by primitive cycle length alone

The fresh-detector theorem yields a language of lengths: there is an inherited-only exact-\(n\) return precisely when \(n\) has at least two distinct prime divisors. No finite directed multigraph has exactly this set as its **primitive closed-walk lengths** (closure of edge words, modulo cyclic shift).

Proof. Every primitive walk lies in a strongly connected component. A component with no branching is a simple directed cycle, contributing just its own primitive length. In a component with branching, let \(d\) be its period and \(\rho>1\) its adjacency spectral radius. For large multiples of \(d\), the closed walks counted with a start have order \(\rho^n\), by Perron–Frobenius on the cyclic classes. Nonprimitive walks are repetitions of shorter closed walks with length at most \(n/2\); their total is \(O(n\rho^{n/2})\), so all sufficiently large multiples of \(d\) contain a primitive return. There are only finitely many components. Choose two distinct primes larger than their periods and all simple-cycle lengths. Their product can occur only in a period-one branching component. But that component then also has primitive returns at all sufficiently large **prime** lengths, a contradiction.

Thus the arithmetic definition of “inherited only” needs a length-dependent view even though the physical binary choices themselves come from a fixed two-letter rule. This does not rule out finite marked tournament rules that generate new heights; it rules out erasing the changing prime-clock address and substituting one finite unlabelled return graph for this specific predicate.

## Exact replay for the pair-comparison and marked-duplication claims

```js
function* boards(n) {
  const r=Array(n).fill(0), e=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){r[i]|=1<<j;if(j>i+1)e.push([i,j]);}
  yield r;
  for(let z=1;z<1<<e.length;z++){
    const [i,j]=e[31-Math.clz32(z&-z)]; r[i]^=1<<j; r[j]^=1<<i; yield r;
  }
}
function H(r,t=new Int32Array(r.length*(1<<r.length))) {
  const n=r.length,F=(1<<n)-1;t.fill(0);
  for(let i=0;i<n;i++)t[(1<<i)*n+i]=1;
  for(let s=1;s<=F;s++)for(let b=s;b;b&=b-1){
    const i=31-Math.clz32(b&-b), v=t[s*n+i];if(!v)continue;
    for(let z=r[i]&~s;z;z&=z-1){const a=z&-z;t[(s|a)*n+31-Math.clz32(a)]+=v;}
  }
  let h=0;for(let i=0;i<n;i++)h+=t[F*n+i];return h;
}
function dup(r,a) {
  const n=r.length;
  return [...r.map((m,i)=>m|((i===a||(m>>a&1)?1:0)<<n)),r[a]];
}
function* paths(r,p=[],used=0) {
  if(p.length===r.length){yield p;return;}
  const v=p.length?r[p.at(-1)]:(1<<r.length)-1;
  for(let i=0;i<r.length;i++)if((v&~used)>>i&1)yield* paths(r,[...p,i],used|(1<<i));
}
const R=[158,60,24,16,32,77,159,62], P=[...paths(R)], pairs=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)pairs.push([i,j]);
const col=pairs.map(([i,j])=>P.reduce((s,q,k)=>s|(q.indexOf(i)<q.indexOf(j)?1n<<BigInt(k):0n),0n));
const pop=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};
const masks=P.map((_,k)=>col.reduce((s,b,j)=>s|((b>>BigInt(k)&1n)<<BigInt(j)),0n));
const ds=masks.flatMap((a,i)=>masks.slice(i+1).map(b=>a^b)).sort((a,b)=>pop(a)-pop(b));
function fixed(chosen, d) {
  const bad=ds.find(x=>!(x&chosen));
  if(bad===undefined)return chosen;
  if(d===0)return null;
  for(let z=bad;z;z&=z-1n){const x=fixed(chosen|(z&-z),d-1);if(x!==null)return x;}
  return null;
}
function adaptive(states,n,d) {
  if(n<=1)return [];
  if(!d)return null;
  const c=2**(d-1);
  for(let j=0;j<col.length;j++){
    const a=states&col[j], k=pop(a);
    if(k<Math.max(1,n-c)||k>Math.min(c,n-1))continue;
    const u=adaptive(a,k,d-1);if(!u)continue;
    const v=adaptive(states^a,n-k,d-1);if(v)return [j,u,v];
  }
  return null;
}
const decoder=adaptive((1n<<BigInt(P.length))-1n,P.length,6), codes=new Set();
for(const m of masks){
  let d=decoder,w="";
  while(d.length){const some=!!(m>>BigInt(d[0])&1n);w+=some?"1":"0";d=d[some?1:2];}
  codes.add(w.padEnd(6,"0"));
}
console.log({codes:codes.size,missing:Array.from({length:64},(_,i)=>i.toString(2).padStart(6,"0")).filter(x=>!codes.has(x)),
  staticSix:fixed(0n,6)===null?"none":"found", dup63:R.map((_,a)=>H(dup(R,a)))});
for(const [height,target,top] of [[15,31,6],[31,63,7]]){
  for(let n=2;n<=top;n++){
    const t=new Int32Array(n*(1<<n));let boardsFound=0, marksFound=0;
    for(const r of boards(n))if(H(r,t)===height){
      boardsFound++;for(let a=0;a<n;a++)if(H(dup(r,a))===target)marksFound++;
    }
    if(boardsFound)console.log({height,n,boardsFound,marksFound});
  }
}
```
