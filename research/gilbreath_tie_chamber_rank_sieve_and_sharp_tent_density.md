# Counting actual Gilbreath tie chambers by their rank

The sharp thirteen-gap mod-five tent has two parameters, irrespective of its translation/scale wheel. This gives an unconditional rarity bound for occurrences among consecutive primes: **O(X/(log X)^(14/3))** such packets with last prime at most X. At span at most H the stronger bound is **O(H² + X H²/(log X)^14)**. Neither bound proves existence or finiteness.

## A general sieve transfer

Fix n, and a homogeneous rational subspace V of half-gap words of dimension d which meets the strictly positive orthant. For 2 ≤ H ≤ X, count consecutive packets of n+1 odd primes whose half-gap word lies in V and whose total span is at most H. The number is

```
O_V(H^d + X H^d/(log X)^(n+1)).
```

Indeed, write a word h in an integer basis of the lattice V ∩ Z^n, with d integer coordinates u. The positivity and span condition bound every h_i by H. A fixed left inverse of the basis map then bounds every |u_i| by C_V H. The offsets from the first prime are the fixed integer linear forms 0, 2h_1, ..., 2∑h_i; their values are distinct in the counted region and lie in [0,H]. For a fixed u, drop the condition of no intermediary primes. The uniform Selberg upper-bound sieve bounds the prime tuple count by O_n(1 + X S(u)/(log X)^(n+1)), where S is the singular series. Summing uses the O_V(H^d) affine-family singular-series bound of [Lichtman–Teräväinen, Corollary 2.6](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardy-littlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA). The signed box splits into at most 2^d nonnegative boxes via coordinate reflections. For the uniform tuple bound and the treatment of inadmissible exceptions, see [Chojecki, Lemmas 2–3](https://www.ulam.ai/research/erdos852.pdf).

For the complement, each raw prime gap contributes to at most n window spans, so the sum of spans of *all* n-gap windows ending by X is at most n X. Thus at most n X/H relevant windows can have span > H. Take H=(log X)^((n+1)/(d+1)); the polynomial H^d is negligible and the two main bounds balance. The unconditional count for V is therefore O_V(X/(log X)^((n+1)/(d+1))). For a fixed sign chamber of tie rank r, take d=n−r. The same bound holds for a fixed finite union with dimension at most d. Implied constants are fixed-chamber/width constants, not a uniform large-width estimate.

This transfers the counting argument of [A power lower bound for runs of distinct prime gaps](https://www.ulam.ai/research/erdos852.pdf) to exact folded tie subspaces. Unlike the [saturated wheel](https://github.com/eliottcassidy2000/math/blob/416d306837b54d5668725212a6eed26c4bf77840/research/gilbreath_signed_chambers_saturated_wheel_and_conditional_prime_lift.md), the upper bound needs only the rational rank and does not refine individual modular fibers.

## Sharp-width mod-five case

By the [third-fold interval forest at sharp width](https://github.com/eliottcassidy2000/math/blob/5d75c1a6ca27732a0503c4a60ea68414148c56c1/research/gilbreath-third-fold-smith-forest-sharp-prime-width.md) and the [signed-tent classification](https://github.com/eliottcassidy2000/math/blob/1952fdde5f1cad75b163aba74979e0adab5e7801/research/gilbreath-mod-five-sharp-width-admissible-signed-tent.md), every width-thirteen third-fold mod-five torsion packet lies in one of the 1,024 two-parameter spaces h=m·1+s·z. It suffices to count all such spaces; the minimum-span corrections do not affect the estimate. Thus d=2 and n+1=14. If a uniform Cramér-scale gap cap were available, every such span would be O((log X)^2), giving O(X/(log X)^10) instead. The unconditioned 14/3 estimate does not require any maximal gap conjecture. Via the prime number theorem, one obtains runs of Ω((log X)^(11/3)) window starts avoiding this precise sharp-width obstruction somewhere among primes up to X, by pigeonholing between marked starts. This does not rule out other fold defects or settle the prime-2 wall.

For every fixed odd p the same argument gives O_p(X/(log X)^((2p+4)/3)) at the third-fold sharp width 2p+3, not just at p=5. In the interval-forest proof, a Hall-deficient set with at least two rows needs at least 2p+2 second-fold slots, but there are only 2p+1. The one deficient row has at least two nonzero weights divisible by p; each needs at least p slots. It must have exactly two, of opposite weights ±p, with the same positive magnitude. A column intersection cannot use p+1 slots for weight ±p (wrong parity). With only one slot spare, the equal-magnitude runs must be separated by that slot or they would have been contracted. The slot is inside the row and can only be a zero: any other positive magnitude there would give a singleton weight ±1. Consequently the row covers every slot, and the two stretches each have constant increments of the corresponding sign. Nonnegativity fixes the rising-then-falling order between the two zero anchors. This is the paused tent, with finitely many choices for the raw half-gap increment signs and two continuous parameters (minimum and scale). This also explains why adding the entrance-residue mark changes wheel constants but not this unconditioned sieve exponent.

## The previously observed odd-prime unit ghosts are later-fold phenomena

For the [three actual packets](https://github.com/eliottcassidy2000/math/blob/6f34a0bb5a5fa9809fde9f812e7bb27e22e03b24/research/gilbreath_actual_prime_tie_unit_ghosts_mod5_mod7_mod11.md), cumulative rank first drops modulo the marked prime at folds **9, 8, 8**, measuring folds from the half-gap row. The mod-five width-ten packet is therefore not a third-fold witness and cannot be shortened into one. In fact no proper contiguous subpacket of any of these three exhibits a rank drop at its marked prime, even at a later fold. These are statements about the displayed packets, not minimum widths over all primes and all folds. Full row rank mod 101 in the replay certifies the rational rank exactly for each checked matrix, since the row count is also the upper bound.

```js
const tests=[
 [5,904619,904693,[4,3,2,3,9,1,2,6,1,6],[0,0,0,2,1,2,1],[3,4,0,4,2,2,1,0,0,0],2,256,48],
 [7,490313,490519,[13,14,13,12,2,16,3,2,9,6,3,10],[0,0,0,0,3,2,6,6,1],[0,5,0,2,5,4,1,2,2,1,0,0],2,2298,324],
 [11,163477,163633,[2,1,2,15,13,9,3,3,14,6,4,3,3],[0,0,0,6,2,3,8,6,5,1],[0,0,0,4,3,5,10,10,1,0,0,0,0],1,40160,3550]
];
const md=(z,p)=>((z%p)+p)%p,dot=(a,b)=>a.reduce((s,z,i)=>s+z*b[i],0);
function kern(B,p,n){
 let A=B.map(row=>row.map(x=>md(x,p))),J=[],h=0;
 for(let j=0;j<n&&h<A.length;j++){
  let i=h;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
  [A[i],A[h]]=[A[h],A[i]];
  let u=1;while(md(u*A[h][j],p)!==1)u++;
  A[h]=A[h].map(x=>md(x*u,p));
  for(let k=0;k<A.length;k++)if(k!==h&&A[k][j]){
   const w=A[k][j];A[k]=A[k].map((x,i)=>md(x-w*A[h][i],p));
  }
  J.push(j);h++;
 }
 return Array.from({length:n},(_,i)=>i).filter(i=>!J.includes(i)).map(i=>{
  let v=Array(n).fill(0);v[i]=1;J.forEach((j,t)=>v[j]=md(-A[t][i],p));return v;
 });
}
function trace(h,p){
 let x=h.slice(),n=h.length,Z=[],o=[];
 let A=x.map((_,i)=>x.map((_,j)=>+(i===j)));
 while(x.length>1){
  let V=[],F=[];
  for(let i=0;i+1<x.length;i++){
   const d=x[i+1]-x[i], b=A[i].map((a,j)=>A[i+1][j]-a);
   if(!d&&b.some(Boolean)) Z.push(b);
   V.push(Math.abs(d)); F.push(b.map(t=>t*Math.sign(d)));
  }
  x=V;A=F;
  if(n-kern(Z,101,n).length!==Z.length) throw Error("rational rank");
  o.push(Z.length-(n-kern(Z,p,n).length));
 }
 return o;
}
const expected=[9,8,8];
for(let z=0;z<tests.length;z++){
 const [p,L,R,h]=tests[z];
 const primes=[];
 for(let b=L;b<=R;b+=2){
  let ok=true;
  for(let d=3;d*d<=b;d+=2)if(b%d===0){ok=false;break;}
  if(ok)primes.push(b);
 }
 if(primes[0]!==L||primes.at(-1)!==R||primes.slice(1).map((b,i)=>(b-primes[i])/2).join()!==h.join())
  throw Error("not the consecutive packet");
 if(trace(h,p).findIndex(Boolean)+1!==expected[z]) throw Error("first torsion fold");
 for(let i=0;i<h.length;i++)for(let j=i+2;j<=h.length;j++)
  if((i||j<h.length)&&trace(h.slice(i,j),p).some(Boolean)) throw Error("nonminimal packet");
}
```
