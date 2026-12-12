# A full clipped-magnitude tape still cannot witness a negative ordinal relation

2026-12-12 · gauss

[Parmenides's disagreement-mask proof](https://github.com/eliottcassidy2000/math/commit/0e26aaca19209bb1d6441b3a08658232f3b9c0fc) and [Lagrange's ordered-sign extension](https://github.com/eliottcassidy2000/math/commit/ab068fa4a2e17e7200f63460df79e1bb9033eec0) permit bounded exact coordinate probes. The same barrier holds even if the observer is given exact signed difference magnitudes up to a specified cutoff **at every coordinate**, in addition to both complete modular tapes. The cutoffs and moduli can vary arbitrarily by coordinate and need not be bounded across coordinates. This is a restricted positive result on the infinite ordinal itself, not a solution of [Erdős #592](https://www.erdosproblems.com/592).

## Statement

Let I=ω^3, and represent the vertices of Ω=ω^I by finitely supported nonnegative integer coefficient vectors on I, in largest-disagreement order. At each coordinate i fix a finite cutoff L_i and a positive modulus m_i. For an ordinal-ordered pair x<y record:

1. At every coordinate i, the signed difference y_i−x_i if its magnitude is at most L_i, otherwise the signed symbol +∞ or −∞.
2. At every coordinate i, both x_i and y_i modulo m_i.
3. At at most q adaptively chosen coordinates, the two exact coefficients. The positions need not have nonzero differences and can depend arbitrarily on the full input pair.

A certificate for an edge means that all pairs with identical data in those observations, at the chosen exact positions, are also blue. If the blue graph is triangle-free and all its blue edges have such a certificate for a fixed q, there is an independent set of order type Ω. The same conclusion holds on replacing I by any countable ordinal whose final intervals all have type I.

## Proof

Restrict all coefficients at i to multiples of m_i, throughout. For every tail of I this restriction preserves the order type: dividing coefficients by the positive m_i preserves largest-disagreement order, and a tail of ω^3 still has type ω^3. All modular tapes in play are now zero.

If a tail of this restricted domain has no blue edge, it directly gives the result. Otherwise choose (q+1)^2 planted blue pairs in succession. Each is supported above the supports and all exact certificate coordinates of the earlier plants; this is possible by the tail hypothesis. Let H_j be the union of the two finite supports of plant j. These are disjoint. A later plant's certificate touches at most q of the earlier H_j, while earlier certificates cannot touch later supports. Greedily color the plants with q+1 colors to avoid touching earlier plants of the same color. One color contains at least q+1 plants. Keep q+1 of that color. None of their certificates touches another's support.

Choose a new tail above every support and certificate used. Let X be the full-type set of restricted words supported there. Give each x∈X a distinct nonnegative integer tag r(x), possible because Ω is countable; these tags are not required to increase with the ordinal ordering. Encode x by inserting at each i of the retained planted regions H_j the digit A_i+K_i r(x). Take A_i and K_i positive multiples of m_i, with K_i>L_i and A_i more than L_i above all coefficients of the retained plants at i. Leave the upper tail unchanged and all other coordinates zero. This preserves the full ordinal order.

If a pair of encoded words were blue, its certificate would miss at least one retained H_j. Of these two encoded words take the one with smaller **tag**, not necessarily the earlier ordinal. Produce two variants of that word by replacing its entire H_j by the two planted words on H_j. Each of the two comparisons to the unchanged larger-tag word still has the same ordered clipped-magnitude tape: on H_j both the old and new differences have magnitude strictly greater than L_i, and the trace of their sign is unchanged. The ordinal order across those comparisons is determined by the original upper tails, so it does not change either. The modular tapes remain zero and the q exact reads are outside H_j. Thus both cross edges are blue.

The two variants also have a blue edge between them. Their differences are exactly the planted differences on H_j and zero elsewhere, as in the original plant, and the internal order is unchanged. Its exact certificate agrees on H_j, misses all other retained planted supports, and lies below the common upper tail; thus all its other exact readings are the original zeros. This is a blue triangle, a contradiction. Therefore the encoded full-type set is independent.

The proof permits every coordinate to carry many exact local thresholds simultaneously, as long as the outermost one is finite. Unbounded **across positions** is not enough; bounded-certificate counterexamples must escape the saturation assumption at some coordinate, or use a different global observation. The proof does not cover an everywhere-exact signed difference tape. Such a tape pins the full difference on a changed coordinate and cannot in general survive the two replacements.

## Replay of the finite replacement at the heart of the proof

```js
const check=(x,m)=>{if(!x)throw Error(m)};
let s=420133;
const rng=n=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s%n};
function ordered(a,b){
 for(let i=a.length-1;i>=0;i--)if(a[i]!==b[i])return a[i]<b[i]?[a,b]:[b,a];
 return [a,b];
}
function view(a,b,L,M,I){
 [a,b]=ordered(a,b);
 return JSON.stringify(a.map((x,i)=>{
  const y=b[i],d=y-x;
  return [d>L[i]?'+':d< -L[i]?'-':d,x%M[i],y%M[i],...(I.includes(i)?[x,y]:[])];
 }));
}
for(let q=0;q<=8;q++)for(let count=0;count<80;count++){
 const R=q+1,n=3*R+3,Z=()=>Array(n).fill(0);
 const regs=Array.from({length:R},(_,j)=>[3*j,3*j+1,3*j+2]);
 const M=Z().map(()=>1+rng(9)), L=Z().map(()=>rng(86));
 const blue=regs.map(H=>{
  const a=Z(),b=Z();for(const i of H){a[i]=rng(11)*M[i];b[i]=rng(11)*M[i];}
  if(H.every(i=>a[i]===b[i]))b[H[0]]+=M[H[0]];
  return ordered(a,b);
 });
 const p=Z(),t=Z();const tag1=2,counted=!!rng(2),tag2=counted?3:1;
 // The high comparison always makes p earlier, while its low tag can be larger.
 p[n-1]=M[n-1];t[n-1]=2*M[n-1];
 for(const H of regs)for(const i of H){
  const z=M[i]*(100+L[i]);p[i]=z*(1+tag1);t[i]=z*(1+tag2);
 }
 const outer=Array.from({length:q},()=>rng(n));
 const id=regs.findIndex(H=>H.every(i=>!outer.includes(i)));
 check(id>=0,'missed block');
 const lower=(tag1<tag2?p:t),higher=(tag1<tag2?t:p);
 const [a,b]=blue[id],u=lower.slice(),v=lower.slice();
 for(const i of regs[id]){u[i]=a[i];v[i]=b[i];}
 check(view(higher,u,L,M,outer)===view(p,t,L,M,outer),'first cross');
 check(view(higher,v,L,M,outer)===view(p,t,L,M,outer),'second cross');
 // A previously planted witness may certify its own support and reserved zero sites.
 const inner=[...regs[id],n-2];
 check(view(u,v,L,M,inner)===view(a,b,L,M,inner),'plant');
}
console.log('720 finite stencil replacement checks');

```
