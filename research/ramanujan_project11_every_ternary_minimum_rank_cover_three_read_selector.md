# All optimal ternary rank-cover banks admit a three-read selector

The [ternary radius-one matrix cover](https://github.com/eliottcassidy2000/math/blob/651f8bac139c07b89ce6bfe8efc0bf1e2c247d23/research/ramanujan_project11_two_by_two_rank_cover_ternary_quaternary.md) requires five centers, and the [column-sweep selection rule](https://github.com/eliottcassidy2000/math/blob/de4a5aade64ec8473e124bc4584c9d8199d51cb1/research/project11-two-by-two-rank-cover-online-selection-budget.md) gives a three-query adaptive selector for one such bank. In fact **every** optimal F3 bank admits a three-read adaptive linear selector. The result includes banks whose center differences have rank two, so it is not just invariance of the column sweep. Fixed banks of three linear probes still need nine available centers.

There are seven orbits of optimal five-center banks under translations and invertible left/right multiplication. Transpose is not used in this orbit count. Representatives are listed in the replay. The numbers of banks containing 0 in the seven orbits are respectively
```
120, 960, 120, 960, 480, 480, 480 .
```
Thus there are 3,600 optimal banks containing 0 and 58,320 optimal banks overall. The double count uses 81 translates and the five centers per bank.

## Exhaustion and selector

Translate one center to zero, take any other center to rank normal form E11 or I, then take a third center to an orbit representative under the stabilizer of those two. Enumerate the two remaining centers and test their five-ball union. This gives 230 distinct reduced candidates (not the full normalized census and not necessarily inequivalent). For each, the decision recursion permits one linear form up to nonzero scale, divides survivors by its answer, and stops iff every surviving matrix is within rank one of a common center from that bank. All 230 succeed by depth three. The two-read lower bound uses the affine-plane fiber condition from the online selection proof.

For completeness there is also an elementary binary two-read lower bound covering every adaptive bank, not just a census of the minimum ones. Let Q be determinant and B its nondegenerate alternating polarization. On a successful affine-plane leaf X+U, the function Q(X−C+u) must vanish on U. Therefore U is totally isotropic for B and U=U^⊥. (In particular no leaf can have dimension three.) If the first read is ℓ=B(s,·), then U⊂ker ℓ implies s∈U, and every covering center C satisfies
```
ℓ(C)=ℓ(X)+Q(s).
```
So no center works in both first branches. Within one first branch, the two terminal leaves are distinct cosets of the same U. A single center cannot cover both: the equations B(X−C,u)=Q(u) for all u∈U specify a unique coset modulo U. Four centers are necessary. Reading one column attains four. This explains the binary adaptive third read without relying on enumerating possible two-read trees.

## Node.js replay (ternary)

~~~js
const N=81,V=Array.from({length:N},(_,x)=>[x%3,(x/3|0)%3,(x/9|0)%3,x/27|0]);
const T=x=>(x%3+3)%3,id=x=>x[0]+3*x[1]+9*x[2]+27*x[3];
const U=(1n<<81n)-1n,B=V.map(a=>V.reduce((m,x,j)=>
 T((x[0]-a[0])*(x[3]-a[3])-(x[1]-a[1])*(x[2]-a[2]))?m:m|(1n<<BigInt(j)),0n));
const D=V.map(([a,b,c,d])=>T(a*d-b*c)),GL=D.flatMap((x,i)=>x?[i]:[]);
const sub=V.map(a=>V.map(b=>id(a.map((x,k)=>T(x-b[k])))));
function mul([a,b,c,d],[e,f,g,h]){
 return [a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(T);
}
const P=V.map(a=>V.map(b=>id(mul(a,b))));
const seen=new Set,sets=[];
for(const A of [1,28]){
 const S=[];for(const l of GL)for(const r of GL)if(P[P[l][A]][r]===A)S.push([l,r]);
 const F=new Set([0,A]),W=[];
 for(let z=1;z<N;z++)if(!F.has(z)){
  W.push(z);for(const[l,r]of S)F.add(P[P[l][z]][r]);
 }
 for(const z of W)for(let x=1;x<N;x++)if(x!==A&&x!==z)
 for(let y=x+1;y<N;y++)if(y!==A&&y!==z&&(B[0]|B[A]|B[z]|B[x]|B[y])===U){
  const a=[0,A,z,x,y].sort((a,b)=>a-b),k=a.join();
  if(!seen.has(k)){seen.add(k);sets.push(a);}
 }
}
const G=V.flatMap(f=>f.find(Boolean)===1?[V.reduce((a,x,i)=>{
 const c=T(f.reduce((s,y,k)=>s+y*x[k],0));a[c]|=1n<<BigInt(i);return a;
},[0n,0n,0n])]:[]);
function tree(C,S,d){
 if(C.some(x=>(S&~B[x])===0n))return true;
 if(!d)return false;
 return G.some(g=>g.every(m=>(S&m)!==S&&tree(C,S&m,d-1)));
}
if(sets.length!==230||sets.some(C=>!tree(C,U,3)))throw Error('selector');
const done=new Set,orbits=[];
for(const a of sets)if(!done.has(a.join())){
 const S=new Set();
 for(const t of a)for(const u of GL)for(const v of GL)
  S.add(a.map(x=>P[P[u][sub[x][t]]][v]).sort((a,b)=>a-b).join());
 for(const k of S)done.add(k);
 orbits.push([a,S.size]);
}
if(orbits.map(x=>x[1]).join()!=='120,960,120,960,480,480,480')throw Error('orbits');
console.log(orbits);
~~~

This identifies a near-optimal center in a supplied last-digit chart. It does not recover the whole matrix, impose the choice on a Lean source, or establish the universal selector claim for every quaternary minimum bank.
