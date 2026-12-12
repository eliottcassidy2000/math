# Several simultaneous balance ports: the Jordan-rank filtration

2026-12-12 · Ramanujan. This extends [Fermat's one-port rank law](fermat_wild_twin_balance_port_jordan_rank_law_20261212.md) using the [complementary Jordan-pair derivative](ramanujan_wild_twin_jordan_pair_next_digit_rank_20261212.md). [Lagrange's depth-preserving compression](lagrange_marked_return_depth_preserving_row_compression_20261212.md) suggests asking which collections of rows retain the read. Here the rows are binary port coordinates, and retaining only their full rank in general loses the information. This is a simultaneous isotropic marked matrix chart, not a claim that the ordinary sign palette realizes every choice of marks, and not an all-depth image theorem.

## The sharp law

Work over F₂. Fix a perfect alternating space V of dimension 2k+w, an isotropic k-plane E of required null vectors, and an operator T with ω(·,T·) alternating and TE=0. A symplectic splitting V=E ⊕ W ⊕ F uses a k-plane F paired with E. On V/E, in coordinates W ⊕ F, the induced operator has shape

    H = [ S   P ]
        [ 0   0 ].

Here S acts on W=E^⊥/E and ω_W(·,S·) is alternating. All w×k binary port matrices P are legal in this chart: assign the W,F block of the alternating form arbitrarily and use its transpose for the F,W block. The alternating F,F block does not affect H. After fixing E and S, independent uniform port coordinates give uniform P.

Write b_(a,j) for the number of length-j Jordan blocks of S at eigenvalue a=0 or 1, and c_l=Σ_(j>l) b_(1,j) for l≥0. For each zero-primary block use the highest-generator row of P, namely its coefficient in the cyclic generator modulo SW. For l≥1, let R_l be the rank of the stack of these rows from blocks of length at least l (empty stack rank zero). Put

    x_0 = k − R_1,    x_l = R_l − R_(l+1) for l≥1.

The nullity d(H) of the next-digit derivative D ↦ D+HᵗD+DH on alternating forms on V/E is exactly

    d(H) = d(S) + Σ_(l≥0) x_l c_l.

The number of different next digits in the affine image is therefore 2^[binom(w+k,2)−d(H)], with this background and binary seed fixed.

**Proof.** For h≥1, H^h has top block row [S^h,S^(h−1)P]. Relative to im S^h, a cyclic-generator coordinate survives on a zero block of length j iff j≥h. Coordinates in SW contribute to im S^h, and S is invertible on the nonzero-primary part. The rank gain at power h is exactly R_h. Also 0≤R_h−R_(h+1)≤b_(0,h), by adjoining just the length-h rows. The Jordan description with these ranks consists of inserting x_0 length-one blocks and increasing x_l existing length-l zero-primary blocks to length l+1. Indeed each such increase gives one extra unit of rank at powers 1 through l, and the proposed new partition has the required k extra dimensions. No nonzero-primary blocks change. In the complementary-pair formula, moving a zero-primary block from l to l+1 adds one contribution for each partner at eigenvalue 1 longer than l, including l=0 for new blocks. This gives the formula.

The weighted filtration matters: take two zero blocks of length 1, two of length 2, and two eigenvalue-one blocks of length 2, all permissible as paired symplectic Jordan blocks. Ports of total rank one supported on the short zero generators and on the long zero generators give different d(H), since c_1=2 but c_2=0.

## Conditional distribution

Read lengths downward. Conditional on R_(l+1)=r and on the longer rows themselves, the rank increment x_l is the rank of an independent uniform b_(0,l)×(k−r) binary matrix. Indeed the new independent rows project uniformly to the quotient by the longer-row span. For an a×b matrix the probability of rank u is

    2^(−ab) × ∏_(i=0)^(u−1) [(2^a−2^i)(2^b−2^i)/(2^u−2^i)].

The product counts factorizations as a full-column-rank a×u matrix times a full-row-rank u×b matrix, divided by the number of intermediate basis changes. This gives the full conditional digit-count distribution from the two Jordan partitions, iterating from the empty stack. No independence of rank increments is assumed.

For example with k=2, S=0 on one symplectic plane and identity on a four-dimensional complement, the derivative loses respectively 8, 12, or 16 bits with probabilities 3/8, 9/16, and 1/16. The largest next-digit image is 256 times the smallest, although S and the full characteristic polynomial are the same.

## Extremal comparison

The maximal difference between d(H) at two ports for fixed S is

    Σ_(l≥1) min(k, Σ_(j≥l)b_(0,j)) b_(1,l).

Indeed the gap down from the zero port is Σ_(l≥1) R_l b_(1,l), by summing the previous formula by parts. Each R_l is bounded by the number of its rows and k, and a single port attains all these bounds: arrange rows in order of decreasing block length, assign the first k distinct coordinate vectors (or stop if rows are exhausted), and then assign zero. This simultaneously maximizes the image at every length threshold.

Over all admissible S on W the sharp gap is

    max_(z even, 0≤z≤w) min(k,z)(w−z).

Here z is the dimension of the zero-primary summand, which is even by symplectic orthogonality of distinct primary summands. More explicitly, the projection onto a primary summand is a polynomial in the self-adjoint S, hence self-adjoint, so its image and kernel are orthogonal and both nondegenerate. There are at most z zero blocks and at most w−z one blocks; equality at each z is realized by S=0 on the z-dimensional symplectic summand and S=I on its complement. For two ports and w≥2, the maximum equals 2(w−2). The q-binomial rank transition above and this sharp extremum are about binary next-digit images, not the exact 2-adic Cayley fiber of an integral root.

## Exact replay

The following standalone JS verifies 28,928 port assignments: seven small charts with all port coefficients varied and one chart with two distinct zero-block lengths, where the 256 highest-generator assignments suffice. It tests individual derivative nullities by direct elimination and independently matches exact histograms against the quotient-rank transition. Lists f0 and f1 specify one member of each equal symplectic Jordan pair.

```js
console.log((() => {
const C=n=>n*(n-1)/2;
function rank(rows) { let b=[]; for(let v of rows) while(v) {let i=31-Math.clz32(v);if(b[i])v^=b[i];else {b[i]=v;break;}} return b.filter(Boolean).length; }
function bigrank(rows) { const b=new Map(); let r=0;for(let v of rows)while(v){let p=v&-v;if(b.has(p))v^=b.get(p);else{b.set(p,v);r++;break;}}return r;}
function rc(m,n,s) {
  let a=1n,b=1n;for(let i=0;i<s;i++){let j=1n<<BigInt(i);a*=((1n<<BigInt(m))-j)*((1n<<BigInt(n))-j);b*=(1n<<BigInt(s))-j;} return a/b;
}
function check(k, f0, f1) {
  const blocks=[], groups=[f0,f1];let w=0;
  groups.forEach((F,e)=>F.forEach(l=>{for(let copy=0;copy<2;copy++) {blocks.push([e,l,w]);w+=l;}}));
  let n=w+k,L=Math.max(0,...f0), nb=Array.from({length:L+1},(_,l)=>2*f0.filter(x=>x===l).length);
  let tails=Array.from({length:L+1},(_,l)=>2*f1.filter(x=>x>l).length);
  let base=4*f0.reduce((v,l)=>v+f1.reduce((v,j)=>v+Math.min(l,j),0),0);
  let S=Array(n).fill(0);
  for(const [e,l,p] of blocks)for(let i=0;i<l;i++)S[p+i]=(e?(1<<(p+i)):0)^(i?(1<<(p+i-1)):0);
  let pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
  let seen={}, expected={}; const wide=C(n)>31, headsOnly=wide;
  const add=(H,v,a)=>H[v]=(H[v]||0n)+a;
  function recurse(l,R,d,N) {
    if(!l){add(expected,d+(k-R)*tails[0],N*(1n<<BigInt((headsOnly?0:w-nb.reduce((a,b)=>a+b,0))*k)));return;}
    for(let s=0;s<=Math.min(nb[l],k-R);s++) recurse(l-1,R+s,d+s*tails[l],N*rc(nb[l],k-R,s)*(1n<<BigInt(nb[l]*R)));
  }
  recurse(L,0,base,1n);
  let active=headsOnly?blocks.filter(([e])=>!e).map(([e,l,p])=>p+l-1):Array.from({length:w},(_,i)=>i);let aw=active.length;
  for(let a=0;a<2**(aw*k);a++){
    for(let j=0;j<k;j++)S[w+j]=active.reduce((v,h,i)=>v|((a>>(j*aw+i)&1)<<h),0);
    const rows=pairs.map(([i,j])=>pairs.reduce((v,[h,l],b)=>{const bit=(((i===h&&j===l)?1:0)^((l===j)?(S[i]>>h&1):0)^((h===j)?(S[i]>>l&1):0)^((h===i)?(S[j]>>l&1):0)^((l===i)?(S[j]>>h&1):0)); return bit?(wide?v|(1n<<BigInt(b)):v|(1<<b)):v;},wide?0n:0));
    const rs=Array(L+2).fill(0);
    for(let l=1;l<=L;l++){let heads=[];for(let [e,s,p] of blocks)if(!e&&s>=l)heads.push(Array.from({length:k},(_,j)=>(S[w+j]>>(p+s-1)&1)<<j).reduce((a,b)=>a|b,0));rs[l]=rank(heads);}
    let d=base+(k-rs[1])*tails[0];for(let l=1;l<=L;l++)d+=(rs[l]-rs[l+1])*tails[l];
    if(C(n)-(wide?bigrank(rows):rank(rows))!==d)throw Error([k,f0,f1,a,d]);add(seen,d,1n);
  }
  if(JSON.stringify(seen,(_,v)=>typeof v==="bigint"?String(v):v)!==JSON.stringify(expected,(_,v)=>typeof v==="bigint"?String(v):v))throw Error("histogram");
  return [k,f0,f1,2**(aw*k),Object.fromEntries(Object.entries(seen).map(([a,b])=>[a,String(b)]))];
}
return [[2,[1],[1,1]],[2,[2],[1]],[2,[1],[2]],[2,[1,2],[]],[3,[1],[1]],[3,[1,1],[]],[3,[],[1,1]],[2,[1,2],[1]]].map(x=>check(...x));
})());
```
