# All four new cubic marks can be confined to single physical chambers

The [all-prime closure result](https://github.com/eliottcassidy2000/math/blob/8569bad4ddfbd38e59d760f159c8fe7ea7e4fa75/research/gilbreath_depth_three_all_prime_moment_closure_cubic_defect_20261214.md) shows that four independent cubic marks are necessary and sufficient, above the linear/quadric bank and its divided reads. Here we choose those four marks with support **one physical chamber each**, even though the [sharp quadratic repair](https://github.com/eliottcassidy2000/math/commit/7a4a7c968fcc8936b828d37f464936515a995ab4) cannot be entirely single-chamber. Support means only one chamber has a nonzero polynomial, not merely that the new cubic residue is confined to one edge.

The 12 cubic channels are the radial edges where q3 is nonzero modulo q2. Use the latter residual class as unit on each such edge. The following four unit channels complete the eight-dimensional image of divided linear reads; a pair lists center then outer ray:
```
( 1, 1, 1) -> ( 2, 1, 0)
( 1, 1, 1) -> ( 0, 1, 2)
(-1,-1, 1) -> (-2,-1, 0)
( 1,-1,-1) -> ( 0,-1,-2)
```

### One-chamber lift of every unit channel

Let e be one of the 12 edges, and choose the triangle on the preceding side in its orthant's boundary order. Denote the triangle rays a (center), v (outer endpoint of e) and w (other outer endpoint). Let (u,s,t) be their normalized ray coordinates. The e-trace is initially q3. The table has q2(v)≠0 in all 12 cases. Subtract the multiple of s q2 that cancels its value at v; this does not touch a. If q2(a)≠0 on e, cancel the remaining value at a with a multiple of u q2, and give the neighbor edge trace zero. If q2(a)=0 on e, the preceding radial edge aw has q2(a)≠0. Give aw a multiple of u q2 on that edge to match the common center value. This adds no cubic residual there, and it vanishes at w. Use trace zero on the outer edge.

If the assigned traces on e and aw are P(u,s) and Q(u,t), with common center value c, the polynomial P(u,s)+Q(u,t)−c u³ realizes all three traces. Set it to zero in every other chamber. Its new cubic edge coordinate is precisely the given unit, up to the common arbitrary orientation sign. All 12 unit channels thus admit single-chamber lifts. Four are necessary by the full defect count; the displayed four are sufficient by the exact rank extension below.

### Exact reproducibility

Start with the JS in the [quadratic facet-rank calculation](https://github.com/eliottcassidy2000/math/blob/9923c1feacd5ca5807ca818686f9910fa43805e9/research/gilbreath_depth_three_rational_quadratic_facet_defect_four_modes_20261214.md). Include **all 64 radial edges** in E (remove `if(vals.some(Boolean))` before `E.push`), and keep the code up to, but not including, its final `if(vr.length...` check, which was restricted to 48 edges. Append the following. The unnormalized J rows differ from genuine jump rows by nonzero scalars, which do not affect ranks of coordinate subspaces or whether the indicated unit directions complement the image.

~~~js
const cubic=(l,[x,y,z],p)=>dot([-l[0],l[0]-l[1],l[1]-l[2],l[2]],[0,x**p,(x+y)**p,(x+y+z)**p]);
const baseNew=(E)=>E.map((e,i)=>{const {a,v,l}=e;const q=[cubic(l,a,2),cubic(l,add(a,v),2)-cubic(l,a,2)-cubic(l,v,2),cubic(l,v,2)];
const x=cubic(l,a,3),z=cubic(l,v,3),w=cubic(l,add(a,v),3)-x-z;
const ev2=cubic(l,add(a,v.map(u=>2*u)),3)-x-8*z;
const w2=(ev2-2*w)/2,w1=w-w2;
const q3=[x,w1,w2,z];
return {i,q,q3,x,z};
}).filter(({q,q3})=>rank([[...q,0],[0,...q],q3])>rank([[...q,0],[0,...q]]));
const N=baseNew(E);

const M=vr.map((_,j)=>N.map(({i})=>J[i].row[j])), basis=[];
for(let k=0;k<N.length;k++){const f=Array.from({length:N.length},(_,i)=>Number(i===k)),r=rank(M);if(rank([...M,f])>r){M.push(f);basis.push(N[k].i);}}

const expected=["1,1,1:2,1,0","1,1,1:0,1,2","-1,-1,1:-2,-1,0","1,-1,-1:0,-1,-2"];
if(N.length!==12||basis.map(i=>key(E[i].a)+":"+key(E[i].v)).join(";")!==expected.join(";"))throw Error("basis");
for(const {i} of N){
 const e=E[i], neighbor=E.find(n=>key(n.a)===key(e.a)&&key(n.v)===key(e.prev));
 if(!e.vals[1]||(!e.vals[0]&&!neighbor.vals[0]))throw Error("single-chamber lift");
}
console.log("12 unit lifts with one chamber each; four chosen supplement the divided linear image");
~~~

This is rational localization; coefficients may require denominators, and the integral generation and torsion questions remain distinct.
