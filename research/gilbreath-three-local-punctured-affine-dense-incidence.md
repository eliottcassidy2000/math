# Sharp three-local incidence well beyond m/3 on punctured ternary affine flags

The [full three-local incidence construction](https://github.com/eliottcassidy2000/math/blob/6cd7c9b7053ff6c90df43291b3fa07c14dcb7863/research/gilbreath-systematic-three-local-full-incidence-range.md) gives sharpness through k≤ceil(m/3) for every flag count. Here is a dense family. For m=3^d−1, d≥2, the exact fixed systematic fan-in-three budget at distance k+1 is

    m + ceil(mk/3),   for every 1 ≤ k ≤ (2m−4)/3.

For example, 26 flags reach distance 17 in 165 total reads, and 80 flags reach distance 53 in 1,467 reads. Repeated checks are allowed and charged separately. The lower bound reads a single nonzero flag: each flag must occur in at least k additional checks, each covering at most three flags.

## Puncturing one point and grouping its missing directions

Use V=F₃^d, flags V minus the origin, and let c=m/2, H=(3^(d−1)−1)/2=(c−1)/3. Fix a direction W. The other directions split into H packets: for each one-dimensional subspace of V/W, choose u lifting a generator; the packet consists of the spans of u+w for w∈W. Within each packet, use the usual affine line checks in the selected directions, except that the line through the origin is removed. Its two exposed flags are ±(u+w).

If all three directions of a packet are selected, regroup their six exposed flags into the two W-parallel lines u+W and −u+W. This restores every degree with only two checks. Select floor(k/3) whole packets for k≤3H, with any remainder supplied by one or two directions of one further packet; keep each exposed pair in that partial packet as a two-flag check. The added W-lines are disjoint across packets, no pair repeats, and all flags have exactly k extra incidences. The count is ceil(mk/3): every check has size three except for k mod 3 checks of size two. As in the general construction, for a support of size s≤k the possible parity cancellations cost at most s(s−1) incidences. Adding the direct reads gives weight at least s(k+2−s)≥k+1. Supports of size at least k+1 already suffice.

## The full punctured bank has large nonsingleton slack

At k₀=3H=c−1, take all packets. The extra bank is now **exactly all affine lines not through the origin**, in every direction. On each two-dimensional linear plane P through the origin, the eight lines missing the origin distinguish all binary labelings of its eight nonzero points. Indeed suppose all their parities are zero. Sum the three permitted lines through a nonzero u in P. The result is the bit at u plus the sum of all six bits outside the radial line spanned by u. Doing the same for −u forces the bits of u and −u to agree. This holds for every radial pair, so the outside sum is zero and the bit at u is zero.

Choose a nonzero support point u. There are H such linear planes through its radial line; distinct ones share no line missing the origin, so their independent local detections force at least H odd extra replies. For support size 2≤s<c, the older pair bound gives at least 2(c−1) total replies. For s≥c, the new argument gives at least c+H. Since 2(c−1)≥c+H, every nonsingleton already has weight c+H **before** adding any extra checks.

Now for k=k₀+t with 0≤t≤H, add checks covering each flag precisely t additional times. For each block of three incidences use the cyclic consecutive triples on any ordering of the m flags, one triple at each position. For each of the at most two remaining incidences, use a partition into triples and a final pair. Since m≡2 mod 3, the total count of these extra rows is exactly ceil(mt/3). The baseline mk₀/3 is integral, so the ceilings add exactly. Singletons now have weight k+1 and other words still have weight at least c+H≥k+1. This extends sharpness to k₀+H=4H=(2m−4)/3. The gain relies on the distinct **planes through a named support point**, not just the number of incidences.

This is a readout theorem, not a new Gilbreath prime endpoint or a theorem about the raw-edge ascent cost. The affine line conventions are the ordinary [finite affine geometry](https://cage.ugent.be/geometry/fining/chap10.html); the mechanism differs from [two-shore deletion repair](https://github.com/eliottcassidy2000/math/blob/cac9292e3e602e828871a12d8f2f2948ac8ef4da/research/gilbreath-three-local-two-flag-deletion-sharp-budget.md), which controls overlapping exposed flags instead of forcing a parity witness in each punctured plane.

## Replay

This verifies incidence and locality for dimensions 2, 3 and 4 at every degree claimed, and all nonzero words at dimension 2.

```js
function make(d,k){
 const Q=3**d,m=Q-1,H=(3**(d-1)-1)/2,k0=3*H;
 function add(a,b){let t=0;for(let j=0,p=1;j<d;j++,p*=3,a=Math.floor(a/3),b=Math.floor(b/3))t+=p*((a%3+b%3)%3);return t;}
 const s=Math.min(k,k0),R=[];
 const emit=(v)=>{for(let a=1;a<Q;a++){let b=add(a,v),c=add(b,v);if(a<b&&a<c)R.push([a,b,c]);}};
 let packet=0;
 for(let u=1;u<Q/3;u++)if(u<add(u,u)){
  const a=3*u,n=Math.min(3,Math.max(0,s-3*packet++));
  for(let j=0;j<n;j++)emit(a+j);
  if(n===3)R.push([a,a+1,a+2],[add(a,a),add(a,a)+1,add(a,a)+2]);
  else for(let j=0;j<n;j++)R.push([a+j,add(a+j,a+j)]);
 }
 const t=k-s;
 for(let i=0;i<Math.floor(t/3);i++)for(let j=1;j<=m;j++)R.push([j,j%m+1,(j+2)%m+1]);
 for(let i=0;i<t%3;i++)for(let j=1;j<=m;j+=3)R.push(Array.from({length:Math.min(3,m-j+1)},(_,x)=>j+x));
 return R;
}
for(let d=2;d<=4;d++){
 const m=3**d-1,max=(2*m-4)/3;
 for(let k=1;k<=max;k++){
  const R=make(d,k),deg=Array(m+1).fill(0);
  for(const row of R){if(row.length>3||new Set(row).size!==row.length)throw Error("locality");for(const x of row)deg[x]++;}
  if(R.length!==Math.ceil(m*k/3)||deg.slice(1).some(x=>x!==k))throw Error([d,k]);
  if(d===2){
   let min=m+R.length;
   for(let a=1;a<1<<m;a++){let w=0;for(let i=0;i<m;i++)w+=a>>i&1;
    for(const row of R)w+=row.reduce((s,j)=>s^(a>>(j-1)&1),0);
    min=Math.min(min,w);
   }
   if(min!==k+1)throw Error([k,min]);
  }
 }
}
```
