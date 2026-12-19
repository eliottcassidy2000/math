# One split spoke suffices at 3; seven pairs suffice at 2

This localizes [Parmenides's Petersen exclusions](https://github.com/eliottcassidy2000/math/blob/f86a015ae15b6d5651b07163310541106a5b1fa0/research/petersen-small-characteristic-charge-exact-five-and-three.md). Use the same standard labeling and contract the spokes to K5. A full charge passes the quotient only when the five spoke sums q_i form a minimal zero-sum list. Write z_i for the charge on outer vertex i and q_i−z_i for its inner partner. A bond's split set names the spokes having exactly one end on that bond shore. Quotient scope means **all unsplit bonds already pass**.

**Ternary dimension 2.** Split sets of size one alone exclude every lift. In F3² there cannot be opposite values or three copies of a value in a minimal zero-sum five-list. There are only four lines, so there is a repeat. If there were just one repeated value a, complete it to a basis using one other list value b. The other two singletons must be signed a+b and signed a−b. Their signs must both be negative to get the required total a across the three singletons, as seen in the a-coordinate. But then the b-coordinate of the three singletons is 1. Thus there must be two repeated values a,b, independent, and a singleton a+b. By rotating the spokes and choosing coordinates, it suffices to check lists (a+b,a,a,b,b), (a+b,a,b,a,b), (a+b,a,b,b,a).

The eleven one-split bond shores with outer vertex 0 and without its inner partner are outer 0 together with whole spoke sets
```
empty, 1, 4, 12, 13, 14, 24, 34, 124, 134, 1234.
```
They can be read directly on the two pentagons: for a nonempty whole-spoke set on a side the contracted side is complete, and the extra half-spoke needs a neighbor among its two neighbors on its own pentagon. The empty side is a singleton. All other columns are these eleven tests rotated. In the first two quotient lists the template at 0 forbids all nine values of z_0; in the third the template rotated to 1 forbids all z_1. Thus the ternary obstruction needs no lift enumeration.

**Binary dimension 4.** The one-spoke tests leave five values at each spoke, and the two-spoke tests finish. Keeping all of those one-spoke tests, it is necessary and sufficient to use seven *groups* of two-split tests (a group means all bonds with a given pair of split spokes). One minimizing menu is 02,03,04,12,13,14,24. Precisely ten seven-group menus are inconsistent; none with six groups is. Both conclusions are specific to the designated K5 contraction and the whole-group test, not a minimum number of individual bonds or a claim about arbitrary perfect matchings.

The [Petersen cycle collar](https://github.com/eliottcassidy2000/math/blob/a47839f738519dd33c9729d4ba67f3bc251e9f36/research/hardy-petersen-balanced-charge-cycle-cutoff.md), the [K6 planar repair transfer](https://github.com/eliottcassidy2000/math/blob/ca0445b292372efd35992a9baee402487df36fce/research/petersen-planar-repair-graph-is-line-k6.md), and the [tripled K5 cut complement](https://github.com/eliottcassidy2000/math/blob/ca0445b292372efd35992a9baee402487df36fce/research/petersen-k6-cut-lattice-k5-orthogonal-complement.md) separate three kinds of information. Here the same named cut has a quotient charge and an internal lift; neither the repair adjacency nor the integral metric gluing tests those assigned charges.

## Replay

```js
const E=Array(10).fill(0);
for(let i=0;i<5;i++)for(const j of [(i+1)%5,i+5]){
 E[i]|=1<<j; E[j]|=1<<i;
}
for(let i=0;i<5;i++){
 const a=i+5,b=(i+2)%5+5; E[a]|=1<<b; E[b]|=1<<a;
}
const connected=s=>{let a=s&-s;for(;;){
 let b=a; for(let j=0;j<10;j++)if(a>>j&1)b|=E[j]&s;
 if(a===b)return a===s; a=b;
}};
const B=Array.from({length:511},(_,j)=>j+1).filter(s=>connected(s)&&connected(1023^s));
const D=Array.from({length:32},()=>[]), split=s=>(s^(s>>5))&31;
for(const b of B)D[split(b)].push(b);
const tern=(a,b)=>(a%3+b%3)%3+3*((Math.floor(a/3)+Math.floor(b/3))%3);
for(const [q,i] of [[[4,1,1,3,3],0],[[4,1,3,1,3],0],[[4,1,3,3,1],1]]){
 for(let z=0;z<9;z++)if(!D[1<<i].some(b=>{
   let c=b>>(i+5)&1?tern(z,z):z;
   for(let j=0;j<5;j++)if(b>>(j+5)&1)c=tern(c,q[j]);
   return c===0;
 }))throw Error("ternary lift");
}
const q=[1,2,4,8,15], A=D.map(v=>new Set(v.map(b=>q.reduce(
 (s,x,j)=>s^(b>>(j+5)&1?x:0),0))));
const P=[]; for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)P.push([i,j]);
const masks=[];
function go(z){
 const i=z.length;
 if(i===5){masks.push(P.reduce((s,[j,k],t)=>
   s|(A[(1<<j)|(1<<k)].has(z[j]^z[k])?0:1<<t),0));return;}
 for(let u=0;u<16;u++)if(!A[1<<i].has(u))go([...z,u]);
}
go([]);
const cnt=Array(11).fill(0);
for(let m=0;m<1024;m++)if(!masks.some(s=>(s&m)===m))
 cnt[m.toString(2).replace(/0/g,"").length]++;
if(masks.length!==3125||cnt.slice(0,7).some(Boolean)||cnt[7]!==10)
 throw Error("binary group count");
```

## Shape of every smallest binary menu

The ten omitted triples are exactly

`{ {c,c+d}, {c,c−d}, {c+2d,c−2d} }`, with c in F5 and d nonzero up to sign.

Thus the missing pairs form a three-vertex path centered at c and the remaining disjoint edge; the path's ends stand at opposite cyclic offsets from c. The affine maps of the five spokes act as Petersen automorphisms, swapping outer and inner cycles when the multiplier is ±2. All ten minimal menus are therefore one orbit. This is complementary to [Shannon's two-cycle proof](https://github.com/eliottcassidy2000/math/blob/cce2436c6c17dd385236231479519d49e923d661/research/petersen-charge-five-state-two-cycle-certificate.md), which proves that the full ten-group menu fails by two transition tables.

In the replay above, construct the omitted mask by taking the pair-index of each of the three displayed pairs. For c=0,...,4 and d=1,2, intersect the 3,125 admissibility masks with its seven-pair complement. None contain the whole complement. These are ten distinct masks, so the certified count of ten excludes all other shapes.
