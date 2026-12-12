# Equality in the cutoff-eight tetrahedral packing has arbitrary binary stacking

[Littlewood's 30-slot certificate](https://github.com/eliottcassidy2000/math/commit/ce2c851d74dda5fdb8037a55211fd08c49cbdf38) fixes the packing density of the integer triangle T₃ in Z³, but that optimum does **not** force a lattice. There are arbitrary binary stackings of equally spaced planes, all attaining density 1/30. In fact, up to translation and permutation of the four root coordinates, these are exactly the nonempty packings for which every center has ten holes in Littlewood's halo. In particular they classify periodic maximizing packings. The concurrent [Shannon](https://github.com/eliottcassidy2000/math/commit/d9a8cc42253f57faeef12b852396bbec74d735f7) and [Riemann](https://github.com/eliottcassidy2000/math/commit/37e2647db32d580d5c03cfad365023660ac5c02a) classifications give the same stacking law; the shorter two-coset physical boundary below is a separate consequence. Mere limiting density in a nonstationary sequence need not forbid sparse local defects.

## The stacks

Let σ_t, t∈Z, have residues in Z/6 with differences σ_(t+1)−σ_t independently **1 or 4**. The centers are
```
y−z=5t,     x+4y≡σ_t mod 6.
```
The pairwise non-overlap test is that every nonzero center difference w has d(w)≥4, with d=maximum of the positive and negative coordinate sums.

- Within a plane, the lattice generated in (x,y) by (2,1) and (−2,2) (and z=y for differences) has no nonzero vector of norm at most three; equivalently, the only such point with y=z and x+4y=0 mod 6 is zero.
- In adjacent planes, the forbidden differences of norm at most three and y−z=5 are (−1,3,−2), (0,2,−3), (0,3,−2), (1,2,−3). Their residues x+4y are 5,2,0,3, exactly excluding all but 1 and 4.
- Planes further apart have |y−z|≥10, impossible for norm at most three.

The density is (1/5)(1/6)=1/30 even for a nonperiodic stack: for each eligible y,z in a box, the count of x in its designated residue differs from one-sixth of the x range by at most one. Constant increments give a lattice; any nonconstant increment word gives a nonlattice pack. If the word is aperiodic, no period can move between planes. This makes nonlattice saturation explicit, not just a possible alternative in the density bound.

## Exact local classification and propagation

Let S={positive sum≤2, negative sum≤1}, and use Littlewood's 64-site halo H around the zero center. The 162 possible other centers whose shadows touch H form the local domain. A minimum-hole placement specifies **every present and absent center in that domain**: an unchosen candidate would cover one of the ten holes or overlap a chosen shadow, so it cannot still be present.

Run the same exact search as the lower-bound certificate, now listing the placements with exactly ten holes. There are **24**. Put x₀=−x−y−z for differences, so that the root-coordinate permutations act on (x₀,x,y,z). There are six unordered pairs of these four coordinates. At each pair, make it y,z by such a permutation. The four patterns with that orientation are precisely the stack neighborhoods with σ₀=0, σ₁∈{1,4}, and σ₋₁∈{2,5}. The domain never reaches a plane beyond ±5 and sees six nearest centers in plane zero, which generate its index-six plane lattice.

The replay then checks translated overlaps between every such local model and every model at each of its asserted neighboring centers. Compatibility requires matching present/absent answers throughout the overlap, and no conflicting present centers anywhere in the union. The **528** compatible ordered local placements preserve the unordered plane orientation. Moreover an in-plane neighbor always has the identical local pattern in its own centered coordinates. This propagates the whole center lattice in that plane and the same choices of adjacent planes throughout. Those two adjacent planes have actual centers in the original patch, and can be propagated in both directions. Iterating recovers the full stack.

There is no room for an extra center outside that stack. Every point of Z³ is within distance three of a stack center: choose the nearest y−z plane (difference at most two), then at each of the five possible difference values the norm-three vectors attain all six values of x+4y mod 6. This establishes maximality and completes the classification. The double count in the original slope certificate implies that every periodic maximum-density packing has ten holes at each center (averaging could not reach 1/30 if any center had more). Periodic maximizers are therefore exactly the corresponding periodic stacks, after the allowed coordinate permutations and translations.

## A literal nonlattice monomial bank

Use alternating increments 1,4 starting from σ₀=0. The stack is the union of two cosets of the index-60 lattice with map 10x+11y+29z mod 60, at residues 0 and 45. Indeed the period lattice has basis (6,0,0), (−4,1,1), and (1,10,0); the vector (3,1,−4) belongs to the other layer and maps to 45. The residues of T₃ are distinct, and the two shifted residue sets are disjoint. For a physical bank lift the tags to (70,11,29), whose 120 full-height sums are distinct and have maximum 490. Start the population copies at 491+60j and 536+60j. This gives exact asymptotic cost 30 with bounded overhead but the centers are **not** one arithmetic progression. The replay verifies the two finite word tests.

### A shorter physical boundary: D(30r+351)

A second two-coset realization reduces the additive term. Use nonnegative tags (1,19,50), and take the first r starts in the ordered list 215, 260, 275, 320, 335, 380, 395, … (215 followed by pairs 260+60j,275+60j for j≥0). The 120 pure sums are distinct and at most 350. The two translate residues are 20 and 35 modulo 60; each has 20 distinct residues and the two supports are disjoint. Only the first five starts are ≤350, and direct checking shows they miss the pure sums. Every translate has diameter 150, so its last address is ≤30r+350 in either parity. This gives D(30r+351) for every dyadic D≥8, outside [the single-progression chart](https://github.com/eliottcassidy2000/math/commit/a8a3d001b6d356439ae4987bfb08521ec1859e86). It is an upper bound, not an exact additive optimum.

## Archive ledger

- [March recursive tiling decomposition](https://github.com/eliottcassidy2000/math/commit/ccec37f10f83a57e664b1c2067b16360631888fa): keep the layer and port identification, not merely the count per layer. Here exactly two port offsets can be exchanged at each plane.
- [Summer stacking dichotomy](https://github.com/eliottcassidy2000/math/commit/7a7982db7233b6fbae8a9dbc80f88a2bf74): the analogous lesson is to test whether locally allowed interfaces compose globally; the two shifts here do, without a long-range obstruction.
- [October guarded endpoint and mass layers](https://github.com/eliottcassidy2000/math/commit/e265436678941418bc34a9eb3b697acd989524d0): boundary compatibility is checked across overlaps rather than inferred from equality of local masses.

## Exact replay

The search portion is adapted from Littlewood's halo certificate, listing all placements at budget ten rather than rejecting budget nine. The additional tests verify the stack model, overlap rigidity and physical tags.

```js


const Z=[0,0,0],add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),key=x=>x.join();
const norm=a=>Math.max(a.reduce((z,x)=>z+Math.max(x,0),0),a.reduce((z,x)=>z+Math.max(-x,0),0));
const raw=(m,fn)=>{const a=[];for(let x=-m;x<=m;x++)for(let y=-m;y<=m;y++)for(let z=-m;z<=m;z++)if(fn([x,y,z]))a.push([x,y,z]);return a;};
const S=raw(2,a=>a.reduce((z,x)=>z+Math.max(x,0),0)<=2&&a.reduce((z,x)=>z+Math.max(-x,0),0)<=1), K=new Set(S.map(key)), bit=i=>1n<<BigInt(i);
function search(P,budget){
 const world=P.filter(a=>!K.has(key(a))), idx=new Map(),cand=[],mask=[],cover=[];
 world.forEach((p,i)=>{let b=0n;
  for(const s of S){const c=sub(p,s),h=key(c);if(norm(c)<=3)continue;
   if(!idx.has(h)){idx.set(h,cand.length);cand.push(c);cover.push(0n);}
   const j=idx.get(h);b|=bit(j);cover[j]|=bit(i);
  }mask.push(b);
 });
 const conflict=cand.map((a,i)=>cand.reduce((z,b,j)=>norm(sub(a,b))<=3?z|bit(j):z,0n));
 const lookup=new Map(cand.map((_,i)=>[bit(i),i])); const All=(1n<<BigInt(cand.length))-1n;
 let nodes=0,dead=0;const chosen=[],holes=[],solutions=[];
 function rec(todo,avail,left){
  nodes++;
  if(!todo){solutions.push({centers:chosen.map(i=>cand[i]),holes:holes.map(i=>world[i])});return false;}
  let best=0n,min=1000,jj=-1;
  for(let i=0;i<world.length;i++)if(todo&bit(i)){
   const b=avail&mask[i];if(!b&&!left){dead++;return false;}
   let n=0;for(let x=b;x&&n<min;x&=x-1n)n++;
   if(n<min){min=n;best=b;jj=i;if(n===0)break;}
  }
  for(let q=best;q;q&=q-1n){const j=lookup.get(q&-q);chosen.push(j);const ans=rec(todo&~cover[j],avail&~conflict[j],left);chosen.pop();if(ans!==false)return ans;}
  if(left){holes.push(jj);const ans=rec(todo&~bit(jj),avail&~mask[jj],left-1);holes.pop();if(ans!==false)return ans;}
  return false;
 }
 const v=rec((1n<<BigInt(world.length))-1n,All,budget);
 return {n:world.length,c:cand.length,nodes,dead,solutions};
}

const E=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]];
const P=raw(3,a=>E.some(e=>norm(sub(a,e))<=2)), H=P.filter(a=>!K.has(key(a)));

const q=search(P,10);
const world=P.filter(a=>!K.has(key(a)));
const near=new Map();for(const p of world)for(const s of S){const a=sub(p,s);if(norm(a)>=4)near.set(key(a),a);}
near.set(key(Z),Z);
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(v=>[x,...v])):[[]];
const keyset=A=>A.map(key).sort().join(";"), m=x=>(x%6+6)%6;
const A0=[...near.values()],groups=new Map(),frame=new Map();
for(const p of perms([0,1,2,3])){
 const wall=[p[2],p[3]].sort().join(":"),coords=a=>p.slice(1).map(i=>[-a[0]-a[1]-a[2],...a][i]);
 for(const b of [2,5])for(const c of [1,4]){
  const pat=keyset(A0.filter(a=>{const [x,y,z]=coords(a),t=y-z,k=m(x+4*y);return t===0?k===0:t===5?k===c:t===-5&&k===b;}));
  if(groups.has(pat)&&groups.get(pat)!==wall)throw Error("orientation ambiguity");
  groups.set(pat,wall);frame.set(pat,coords);
 }
}
const V=q.solutions.map(a=>{const c=[Z,...a.centers],pat=keyset(c);return {c,pat,A:new Set(c.map(key))};});
if(groups.size!==24||new Set(V.map(u=>u.pat)).size!==24||V.some(u=>!groups.has(u.pat)))throw Error("class");
let checked=0,same=0;
for(const v of V)for(const c of v.c.slice(1)){
 const C=frame.get(v.pat)(c), cop=C[1]===C[2];
 const compat=V.filter(u=>{
  for(const a of v.c){const w=key(sub(a,c));if(near.has(w)&&!u.A.has(w))return false;}
  for(const a of u.c){const w=key(add(a,c));if(near.has(w)&&!v.A.has(w))return false;}
  for(const a of v.c)for(const b of u.c){const m=norm(sub(a,add(b,c)));if(m&&m<4)return false;}
  return true;
 });
 if(!compat.length||compat.some(u=>groups.get(u.pat)!==groups.get(v.pat)||(cop&&u.pat!==v.pat)))throw Error("propagation");
 checked+=compat.length;if(cop)same++;
}
const fundamental=raw(3,a=>norm(a)<=3), res=(d)=>new Set(fundamental.filter(a=>a[1]-a[2]===d).map(a=>m(a[0]+4*a[1])));
if(JSON.stringify([...res(5)].sort())!==JSON.stringify([0,2,3,5]))throw Error("gaps");
if(fundamental.some(a=>norm(a)>0&&a[1]===a[2]&&m(a[0]+4*a[1])===0))throw Error("within plane");
for(let t=-2;t<=2;t++)if(res(t).size!==6)throw Error("maximality");
console.log({near:near.size-1,searchNodes:q.nodes,patterns:groups.size,walls:new Set(groups.values()).size,compatible:checked,samePlane:same});

const T=h=>raw(h,a=>a.every(z=>z>=0)&&a.reduce((r,z)=>r+z,0)<=h);
const value=(a,b)=>a.reduce((n,x,i)=>n+x*b[i],0), f=T(7).map(a=>value(a,[70,11,29]));
const s=T(3).map(a=>value(a,[10,11,29])%60);
if(new Set(f).size!==120||Math.max(...f)!==490||new Set(s.concat(s.map(z=>(z+45)%60))).size!==40)
 throw Error("physical bank");
const tags=[1,19,50], pure=T(7).map(a=>value(a,tags)), X=T(3).map(a=>value(a,tags));
const starts=[215,260,275,320,335], mod60=x=>((x%60)+60)%60;
if(new Set(pure).size!==120||Math.max(...pure)!==350||Math.max(...X)!==150||
new Set(X.flatMap(x=>[mod60(x+20),mod60(x+35)])).size!==40||
starts.some(t=>X.some(x=>pure.includes(t+x))))throw Error("boundary 351");

```
