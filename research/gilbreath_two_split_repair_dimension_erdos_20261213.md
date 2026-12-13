# The two-slot Gilbreath repair locus has dimension one

**PROVED** lattice-growth criterion; **FINITE-EXACT** for the two-repairs-cancel witness. Not a claim about consecutive primes.

In [the nonadditivity witness](https://github.com/eliottcassidy2000/math/commit/c46ede36ea93e737c366fd2c170717933171afa7), the labels are 3,5,7,11,17,19,31,47,71,73. Let x split the half-gap (31,47) and y split (47,71). Their real ranges are (0,8) and (0,12). Unlike the subset-deck setup, both insertions always occur and their locations vary. The historical choices 37 and 59 give (3,6), at apex 2. Count all integral positions giving apex 0 or 1 after dilating the old tape.

## Lattice-growth criterion

For d disjoint slots, the apex F is continuous and affine integral on a finite rational polyhedral partition of the real split box. Start with the split coordinates and their complements as affine forms, and subdivide each cell on the zeros of signed differences before taking absolute values. In the tape dilated by the integer k, a split vector z has apex kF(z/k).

If no full-dimensional cell has identically zero apex, there are O(k^(d−1)) binary-producing positions. On a cell with F(u)=a·u+b and a nonzero coefficient a_i, fix the other integer coordinates; the equation a·z+kb=0 or 1 leaves at most two choices of z_i. A positive constant cell contributes nothing for k≥2，because its height is a positive integer before dilation. Boundary points lie in closures of full-dimensional cells. Conversely, an open zero cell contains a fixed small box giving at least a constant times k^d exact-zero positions for large k. Thus positive-density repair requires a full-dimensional zero region.

## Exact example

Clipping gives 59,008 full-dimensional sign cells and no identically zero apex on any of them. Nevertheless the apex vanishes on the segment y=2x+4, 1/2≤x≤1. In the dilated tape choose any integer X between ceil(k/2) and k, and set Y=2X+4k. These positions are strictly inside the two ranges and give floor(k/2)+1 exact-zero repairs. Thus there are **Θ(k) binary repairs among (8k−1)(12k−1) pairs**. Repair counts do not add across the two sites; they grow along a correlated line with zero density.

The [single-slot result](https://github.com/eliottcassidy2000/math/blob/10cf732743be00ed70bdd835cb719865e7710335/research/gilbreath_split_coordinate_repair_density_erdos_20261213.md) gives bounded counts when all zeros are isolated. For primes, the joint question is whether fillers hit thin affine sets together or prime-side constraints force an open zero cell. The dilated labels are not asserted to be prime.

## Exact replay (JavaScript)

Polygon vertices are primitive integer homogeneous triples. The code checks total area 96, absence of zero cells, and the particular zero edge. Both children of every genuine sign split have positive area; lower-dimensional faces are retained in their closures.

```js
const P=[3,5,7,11,17,19,31,47,71,73]
const G=P.slice(1).map((v,i)=>(v-P[i])/2)
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a)
const gcdB=(a,b)=>b?gcdB(b,a%b):a<0n?-a:a
const cross=([a,b,c],[d,e,f])=>[b*f-c*e,c*d-a*f,a*e-b*d]
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0)
const same=(a,b)=>a.every((v,i)=>v===b[i])
function norm(p){
  if(p.some(q=>!Number.isSafeInteger(q)))throw Error('integer exceeded')
  let d=gcd(gcd(p[0],p[1]),p[2]);if(p[2]<0)d=-d
  return p.map(v=>v/d)
}
function clip(poly,L,sgn){
  const out=[]
  for(let i=0;i<poly.length;i++){
    const a=poly[i],b=poly[(i+1)%poly.length],u=sgn*dot(a,L),v=sgn*dot(b,L)
    if(u>=0)out.push(a)
    if((u<0&&v>0)||(u>0&&v<0))out.push(norm(cross(cross(a,b),L)))
  }
  return out
}
function area(poly) {
  let u=0n,v=1n
  for(let i=0;i<poly.length;i++){
    const [x,y,z]=poly[i].map(BigInt),[X,Y,Z]=poly[(i+1)%poly.length].map(BigInt)
    u=u*z*Z+v*(x*Y-y*X);v=v*z*Z
    const d=gcdB(u,v);u/=d;v/=d
  }
  const d=gcdB(u,2n*v);return [u/d,2n*v/d]
}
function add([a,b],[c,d]){
  const u=a*d+b*c,v=b*d,f=gcdB(u,v);return [u/f,v/f]
}
let row=G.map(g=>[0,0,g]);row.splice(7,1,[0,1,0],[0,-1,G[7]]);row.splice(6,1,[1,0,0],[-1,0,G[6]])
let cells=[[[[0,0,1],[8,0,1],[8,12,1],[0,12,1]],row]]
while(cells[0][1].length>1){
  const next=[]
  for(const [poly,a] of cells){
    const z=a.slice(1).map((q,i)=>q.map((v,j)=>v-a[i][j]))
    let pieces=[[poly,[]]]
    for(const L of z){
      const more=[]
      for(const [p,b] of pieces){
        const s=p.map(v=>dot(L,v))
        if(s.every(v=>v>=0))more.push([p,b.concat([L])])
        else if(s.every(v=>v<=0))more.push([p,b.concat([L.map(x=>-x)])])
        else for(const sign of [1,-1])more.push([clip(p,L,sign),b.concat([L.map(v=>sign*v)])])
      }
      pieces=more
    }
    next.push(...pieces)
  }
  cells=next
}

const zero=cells.filter(([, [L]])=>L.every(x=>x===0))
const whole=cells.reduce((s,[p])=>add(s,area(p)),[0n,1n])
const A=[1,10,2], B=[1,6,1]
const hasSegment=cells.some(([p,[L]])=>p.some((a,i)=>{
  const b=p[(i+1)%p.length]
  return (same(a,A)&&same(b,B)||same(a,B)&&same(b,A))&&!dot(a,L)&&!dot(b,L)
}))
if(cells.length!==59008||zero.length||whole.join()!=='96,1'||!hasSegment)
  throw Error('polyhedral census mismatch')
console.log({cells:cells.length,zeroAreaCells:zero.length,hasSegment})
```
