# One unrestricted coordinate and an exact derivative budget for mixed-shift gluing

Two refinements of the [two-shift Ferrers transfer](./gauss_erdos25_ferrers_shifted_valuation_gluing_20261212.md), [Euler's multi-shift section compression](https://app.slack.com/archives/C0CR5PHT4LR/p1797058187181109), and the [sharp event-size law of Neményi](https://github.com/eliottcassidy2000/math/commit/9dbd27236bcd514ff9a953ebed10a7aee13e6979) (also [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797058214603589)).

## 1. The collision factor is the least common multiple of the slopes

Fix distinct integer phases \(a_1,\ldots,a_k\), \(k\ge2\), and put \(f(X)=\prod_i(X-a_i)\). Let \(P\) be the law of all prime valuations of \(n-a_i\) for one Haar \(n\), and \(Q\) the law using independent integers for the different phases. At **every** prime the maximum ratio of the local \(P,Q\) cell probabilities is
\[
             M_p=(1-1/p)^{-(k-1)}p^{\max_i v_p(f'(a_i))}.
\]
Consequently the collision-corrected leading constant in the sharp event-size law has the elementary closed form
\[
 \sup_{Q(E)\le\delta}P(E)\ \sim\
 e^{\gamma(k-1)}\,\operatorname{lcm}_{i}|f'(a_i)|\,
                  \delta\big(\log\log(1/\delta)\big)^{k-1}.
\]
The lcm, not the maximum of the integer slopes, allows the maximizing phase to change at each prime.

**Local proof.** For any nonempty valuation cell let \(t=\max_i v_p(n-a_i)\). This is the depth of its exit from the marked residue tree: \(n\bmod p^t\) agrees with a marked residue, then \(n\bmod p^{t+1}\) avoids all the \(r\) marked children there. The valuation vector is constant on that exit, with \(P\)-mass \(p^{-t}(1-r/p)\) and \(Q\)-mass \((1-1/p)^kp^{-\sum_j v_p(n-a_j)}\). For any mark \(a_i\) in the exit's parent residue, \(v_p(n-a_i)=t\). For \(j\ne i\), if \(a_j\) shares that residue then \(v_p(n-a_j)=t\le v_p(a_i-a_j)\); otherwise these valuations are equal. Hence the normalized ratio is
\[
       (1-1/p)^{k-1}L_p
         =\frac{p-r}{p-1}p^{\sum_{j\ne i}v_p(n-a_j)}
         \le p^{v_p(f'(a_i))}.
\]
Go beyond all collision depths on the branch of any maximizing \(a_i\), then exit it. It has one marked child and all the inequalities are equalities. This also covers fully occupied nodes (their exits have zero mass). Multiply this local result into the sharp constant \(\left(\prod_{p\le y} M_p\right)/(\log y)^{k-1}\to e^{\gamma(k-1)}\operatorname{lcm}|f'(a_i)|\) via [Mertens's product theorem](https://geodesic.mathdoc.fr/item/JRAM_1874__78/), using the preceding sharp event-size law.

Examples: consecutive \(k\) phases give collision factor \((k-1)!\), since \(i!(k-1-i)!\) divides that factorial and an end phase attains it. Three phases \(0,x,x+y\) with positive \(x,y\) give \(xy(x+y)/\gcd(x,y)\): at every prime the two largest among the three edge valuations are realized by one vertex, and the smallest is \(v_p(\gcd(x,y))\).

### Optimal phase layouts and a single missing mark

Every collision lcm is divisible by \((k-1)!\). In fact among \(k\) phases choose a largest residue class modulo \(p\), of size \(m\ge\lceil k/p\rceil\); at each of its phases the intra-class differences contribute \(m-1\) to the local slope exponent before scaling that class by \(p^{-1}\). Induction on the number of recursive class splits gives a maximum at least \(m-1+v_p((m-1)!)\ge v_p((k-1)!)\), by Legendre's formula. If a chosen class contains all phases, scaling reduces the largest pair-collision depth, which supplies the induction in this case. The left endpoint's slope is at least \((k-1)!\), with equality only for consecutive phases; so the minimum gluing constant occurs precisely at an interval of \(k\) integers.

For the single-hole set \(\{0,1,\ldots,k\}\setminus\{h\}\), \(1\le h<k\), the collision factor **divided by \((k-1)!\)** is exactly \(k/\gcd(k,h)\). Write \(d=\gcd(k,h)\), \(c=k/d\), \(e=h/d\). At the phase \(i\ne h\) the slope magnitude is \(i!(k-i)!/|i-h|\). The ratio of \(c(k-1)!\) to this magnitude is the positive integer
\[
 \left|e\binom{k-1}{i}-(c-e)\binom{k-1}{i-1}\right|,
\]
with out-of-range binomial coefficients zero. Conversely \((k-1)!\) divides the collision factor, and the slope at 0 imposes \(k\mid h\,(\text{collision factor}/(k-1)!)\), giving the required multiple of \(c\).

In particular for even \(k\) the unique next smallest layout up to translation is the midpoint-hole layout, with factor \(2(k-1)!\). For a layout with a gap immediately after its \(h\)-th mark, compare its two endpoint products with those of the one-gap layout in that position. The respective ratios over \((k-1)!\) are at least \(k/h\) and \(k/(k-h)\); a second unit of gap makes both strict. Both can be at most 2 only when \(h=k/2\) and there is exactly one unit of gap. If \(3\mid k\) and \(k\) is odd, the next factor is \(3(k-1)!\): the same two-endpoint test rules out 2, and the hole \(h=k/3\) attains 3.

## 2. One coordinate may have arbitrary section width

In a mixed-shift row tensor on \(k\) factor labels, allow the first coordinate's sections to be **arbitrary** as sets of other-index tuples. Suppose only that for every coordinate \(i=2,\ldots,k\), its labels split into \(w_i<\infty\) chains of sections ordered by inclusion. Then the activated union on the integers has logarithmic density equal to the unactivated Haar width. It works with overlapping prime support and arbitrary finite activation delays. A complete-rectangle upper envelope can be built with at most \(\prod_{i=2}^k [w_i(K+1)]\) boxes, with independent-product error at most \(\sum_{i=2}^k w_i/K\) and same-integer Haar error \(O((\log\log K)^{k-1}/K)\) for fixed data.

**Proof.** On the independent Haar coordinates, compress each of coordinates \(2,\ldots,k\), one at a time. Within a section chain, put each label in the bin determined by the integer part of \(K\) times its section's independent Haar width; replace a section by the union of all sections in its bin. This is a saturation of the actual index relation in that coordinate. For a fixed independent valuation in that coordinate, look at the highest active bin in each chain. The old sections from lower bins are contained in every active section in the highest bin; the supremal width in that bin is larger than the width of any one active section there by at most \(1/K\). Thus the product error is at most \(w_i/K\). Saturating along one coordinate preserves inclusion of sections at any different, uncompressed coordinate: any witness with a fellow label in the same bin remains a witness when we move to the larger section. This justifies the whole sequence.

Now fix the bin (and chain) in each of coordinates \(2,\ldots,k\). The integers on the arbitrary first axis that have any tuple in the fixed bins can be kept as **one unpruned left family**. Saturation makes that slice completely rectangular: every combination of labels on the selected bins is allowed for every such left label. No bound on how many mutually incomparable first-axis sections occur is used. This is the prescribed finite upper envelope. Apply the sharp gluing bound to its difference from the true event. As in the two-axis proof, [Davenport–Erdős](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/2/1/93274/on-sequences-of-positive-integers) approximates each of its finitely many shifted multiple unions from inside by periodic sets with arbitrarily small upper logarithmic error. An actual finite row family gives an eventual lower approximation by continuity of Haar measure; now send the bin width to zero. This proves the density statement, not unrestricted Erdős #25.

**Strict example.** For odd primes \(p_1<p_2<\cdots\) and phases \(0,1,2\), use factors \((2p_i,p_j,p_l)\) precisely when \(j<i<l\). All products determine their rows uniquely. The first-axis sections for \(i\ge2\) form an infinite antichain, since increasing \(i\) admits extra smaller-prime labels and disallows some larger-prime labels. The other two axes are single chains. The projection tails have widths \(1/2,1,1\); fixed patterns of bounded width in every axis do not give this conclusion. In fact the activated union has natural density \(1/2\): take three successive disjoint finite prime intervals with each reciprocal mass arbitrarily large, assigned in increasing order to phases \(1,0,2\). That finite rectangle catches nearly all even integers by CRT once its finite delays have passed, while the full union contains only even integers.

## Replay

The calculation checks 200 phase configurations at five primes and 2,076 nonempty valuation cells for the exact local maximum. For 48 three- and four-axis tensors, it checks 120 compression steps and 1,575,936 weighted product-state tests, including persistence of section inclusion on the later axes. The replay requires only Node.js.

```js
// Node.js exact finite checks.
const assert = x => {if(!x) throw Error("replay failed")};
const val=(n,p,h)=>{let j=0;while(j<h&&n%p===0){j++;n/=p}return j};
let cells=0,cases=0,boards=0,steps=0,atoms=0;
for(const p of [2,3,5,7,11])for(let s=0;s<40;s++){
 const A=[...new Set(Array.from({length:3+s%5},(_,j)=>(s+1)*j*j+((j+3)*s%7)))];
 const H=1+Math.max(...A.flatMap((a,i)=>A.slice(i+1).map(b=>val(a-b,p,20))));
 const M=p**H, h=Array(H+1).fill(0), count=new Map;
 for(let n=0;n<M;n++){
  h[val(n,p,H)]++;const key=A.map(a=>val(n-a,p,H)).join(",");
  count.set(key,1+(count.get(key)||0));
 }
 const exponent=Math.max(...A.map(a=>A.reduce((sum,b)=>sum+(b===a?0:val(a-b,p,H)),0)));
 const weight=BigInt(p)**BigInt(exponent), k=BigInt(A.length-1);let witness=false;
 for(const [key,num] of count){
  const product=key.split(",").map(Number).reduce((f,i)=>f*BigInt(h[i]),1n);
  const left=BigInt(num)*BigInt(M)**k*BigInt(p-1)**k;
  const right=product*weight*BigInt(p)**k;
  assert(left<=right);witness ||= left===right;cells++;
 }
 assert(witness);cases++;
}
const D=[2,3,4,5], labels=[0,1,2,3], M=60;
const tuples=k=>k===0?[[]]:tuples(k-1).flatMap(a=>labels.map(x=>[...a,x]));
const keys=(a)=>a.reduce((s,i)=>4*s+i,0);
const sig=Array.from({length:M},(_,n)=>D.map(d=>+(n%d===0)).reduce((s,b,i)=>s+(b<<i),0));
const states=[...new Set(sig)].map(m=>[m,sig.filter(x=>x===m).length]);
const wstates=k=>k===0?[[[],1]]:wstates(k-1).flatMap(([a,w])=>states.map(([m,f])=>[[...a,m],w*f]));
for(let seed=0;seed<48;seed++){
 const k=3+seed%2, K=2+seed%5, T=tuples(k), S=wstates(k);boards++;
 const hit=(R,M)=>R.some((b,j)=>b&&T[j].every((x,i)=>M[i]>>x&1));
 let R=T.map(a=>[0,1,2].some(z=>a.slice(1).every((x,j)=>x>=((seed*(j+3)+a[0]*(z+2)+j*z*z+7*z)%5))));
 for(let i=1;i<k;i++){
  let section=(i,t)=>T.filter((a,j)=>a[i]===t&&R[j]).map(a=>a.filter((_,j)=>i!==j));
  for(let j=i;j<k;j++)for(let t=0;t<3;t++)for(const a of section(j,t)){
    let b=[...a];b.splice(j,0,t+1);assert(R[keys(b)]);
  }
  const L=wstates(k-1), W=labels.map(t=>{const A=section(i,t);return L.reduce((n,[m,w])=>n+(A.some(a=>a.every((x,j)=>m[j]>>x&1))?w:0),0);});
  const B=W.map(w=>Math.floor(K*w/M**(k-1)));
  const U=T.map(a=>labels.some(t=>{let b=[...a];b[i]=t;return B[t]===B[a[i]]&&R[keys(b)]}));
  let lost=0;
  for(const [m,w] of S){const l=hit(R,m),u=hit(U,m);assert(!l||u);if(u&&!l)lost+=w;atoms++;}
  assert(K*lost<=M**k);R=U;steps++;
 }
}
console.log({cases,cells,boards,steps,atoms});
```
