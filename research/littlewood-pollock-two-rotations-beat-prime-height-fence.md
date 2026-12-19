# Two Pythagorean rotations beat the single-step Pollock height fence

The [single-rotation theorem](./littlewood-pollock-pythagorean-solid-rotation-exact-jumps.md) gives sharp center P+5 for a jump 16P on the FCC quartet. Can cheaper single moves be composed without changing the center, norm, singleton or parity sheet? Yes. At P=23 the exact multi-step threshold is 14 rather than 28.

For a deviation vector (x,y,z), the four centered indices are A+(x+y+z,x−y−z,−x+y−z,−x−y+z). Keep A=14. Take the following two rotations:
```
(1,1,8)   →  (1,−7,4)  →  (−5,−5,4)
product 8 →       −28  →         100
```
First apply (a,b,c)=(5,12,13) on (y,z), then apply (3,−4,5) on (x,y). The norm is always 66 and the parity mark is always (odd,odd,even). The three index quartets, in this order, are
```
(24,6,6,20), (12,18,2,24), (8,10,10,28).
```
Their total tetrahedral sums are 3700, 3556 and 4068 respectively. Thus the normalized jumps, after dividing by 16, are −9 and +32. They compose to +23 and retain strict positivity. The repeated indices are allowed by Pollock's conjecture.

## Exhaustive lower bound for chains of *any* length

At center A, positivity requires each deviation coordinate to have absolute value at most A−2, by averaging the two index entries with each fixed sign. Enumerate the cube with that bound, keep FCC parity and test the four indices directly. A legal graph edge keeps one coordinate and preserves the squared norm of the other two. For two such ordered pairs (p,q),(r,s) of equal squared norm R≠0, their unique rotation has cosine (pr+qs)/R and sine (ps−qr)/R. Reduce all three integers by their common gcd. A coordinate-plane primitive Pythagorean rotation as in the previous note must have even reduced sine numerator. Allow every rotation with that condition, including half-turns and negative cosines: this gives a **supergraph**, so a no-result is still decisive.

At A=13 the supergraph has 1,771 vertices, 5,424 edges and 246 components. No component has two products differing by 92, despite actual pairs of positive quartets at that center with the required difference, same norm and same parity. For example (−8,1,−1) and (4,5,5) both have norm 66 but may not be joined through this positive graph at A=13. The set of allowed vertices grows monotonically with A, so no smaller center works. At A=14 the explicit chain above is legal in the original, narrower model. This is a bounded component certificate, not a claim of general reachability for all prime steps.

A separate invariant explains part of the separation from paired cube-root models: modulo 3 every primitive planar Pythagorean rotation is a signed permutation (3 cannot divide the hypotenuse, and one leg is divisible by 3). Thus a chain of such rotations in any coordinate planes preserves the number of zero coordinates mod 3. This applies also in the doubled coordinates of Hadamard's Pell chart. There, for m=3k with 3 not dividing k, the pinned equation forces XYZ≡2k mod 3. These witnesses are on the all-unit sheet, and rotation cannot reach any paired point, even if the cubic sum is allowed to change along the way.

The conclusion applies to the same four-slot local model as the single-step fence. It does not assert that the fifth summand, center or norm can be chosen for a prescribed integer target. It complements the [nonpaired Pell construction](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md): the Pell construction certifies fixed target roots, while the rotation-chain certificate controls allowed motion between targets. The positive intermediate requirement is essential; matching the endpoint sum and square shell alone is insufficient.

## Exact replay
```js
function replay(){
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const f=([x,y,z])=>[x+y+z,x-y-z,-x+y-z,-x-y+z];
function shells(A,P){
 const X=A-2, V=[], buckets=new Map();
 for(let x=-X;x<=X;x++)for(let y=-X;y<=X;y++)for(let z=-X;z<=X;z++)if((x+y+z)%2===0&&Math.min(...f([x,y,z]))>=-X){const v=[x,y,z],id=V.push(v)-1;
 for(let k=0;k<3;k++){const i=(k+1)%3,j=(k+2)%3, R=v[i]**2+v[j]**2;if(!R)continue;
 const key=[k,v[k],R].join(',');if(!buckets.has(key))buckets.set(key,[]);buckets.get(key).push(id);}}
 const parent=V.map((_,i)=>i),find=i=>parent[i]===i?i:parent[i]=find(parent[i]);let edges=0;
 for(const [key,ids] of buckets){const [k,,R]=key.split(',').map(Number),i=(k+1)%3,j=(k+2)%3;
 for(let b=1;b<ids.length;b++)for(let a=0;a<b;a++){const v=V[ids[a]],w=V[ids[b]],c=v[i]*w[i]+v[j]*w[j],s=v[i]*w[j]-v[j]*w[i],g=gcd(R,gcd(c,s));
 // Even sine numerator: liberalize to allow negative cosine and sign flips.
 if((s/g)%2===0){parent[find(ids[a])]=find(ids[b]);edges++;}}}
 const seen=new Map();let hit=null;
 V.forEach((v,i)=>{const r=find(i),p=v[0]*v[1]*v[2];if(!seen.has(r))seen.set(r,new Map());const M=seen.get(r);for(let d of [-4*P,4*P])if(M.has(p+d))hit=[v,M.get(p+d)];M.set(p,v);});
 return {n:V.length,edges,components:seen.size,hit};
}
return [shells(13,23),shells(14,23)];}
console.log(replay());
```
