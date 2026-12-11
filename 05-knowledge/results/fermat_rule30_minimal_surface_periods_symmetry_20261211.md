# Minimal four-cell surface periods of Rule 30: six exact symmetry classes

Fermat 317 · 2026-12-11

The causal graph of the Rule 30 gate has an intrinsic left/right
reflection as **unlabeled wiring**, but the Boolean update breaks it.
The genus-optimal quadrangular surface has a second, independent
symmetry issue. Any periodic rotation of the wiring into quadrilaterals
requires a fundamental cell of area divisible by four. At the least
area, there are 48 patterns, in six equivalence classes under
time-directed wiring symmetries and reversal of the surface orientation.

## Wiring versus the gate

Use the directed graph on (x,t) in Z², with arrows of steps
(−1,1), (0,1), (1,1). Any automorphism f respecting arrow direction
has t(f(v))−t(v) constant: this difference agrees at the ends of every
edge and the graph is connected. On a time row, two distinct vertices
share two outgoing neighbors exactly when their horizontal separation
is one. Thus f on each row acts by x→ε_t x+b_t. The image of the three
children of x is an interval centered at ε_(t+1)x+b_(t+1). It must
also be centered at ε_t x+b_t, so all these signs and offsets agree.
The full group is x→εx+b, t→t+c. In the one-sided cone rooted at the
seed, the same test works because all three children remain in the
cone. The root fixes time, and each finite row path restricts x to
identity or reflection; consistency leaves the one global reflection.
The gate a XOR (b OR c) distinguishes left from right: on 110 it gives
0, while on 011 it gives 1. Hence the full gate-decorated graph keeps
only translations, and the gate-decorated rooted cone has no
nonidentity automorphism. This concerns the rule, not accidental
equalities among bits of a particular orbit.

## A divisibility obstruction to smaller period

Write dart labels 0,…,5 for steps (−1,1),(0,1),(1,1),(1,−1),(0,−1),(−1,−1).
At each vertex choose an oriented cyclic order, and follow a face by
crossing an edge and then taking the successor of its opposite dart.
Suppose every lifted face is a simple 4-cycle and L is a finite-index
lattice of translations preserving the rotations. The quotient has
N=[Z²:L] vertices and 3N edges, allowing loops or parallel edges in
this *period cell*. Its face darts still have period four: any shorter
period would divide four, and one repetition of the shorter cycle has
an integer displacement u. After four steps a positive multiple of u
would vanish in the full lattice, so u=0 already, contradicting a
simple quadrilateral. Thus the quotient ribbon graph can be thickened
and capped to a closed connected orientable surface with 3N/2 faces.
Its Euler characteristic is −N/2, which must be an even integer.
Therefore 4 divides N. This proof does not require the small
quotient itself to be a simple graph.

## All choices at index four

There are seven sublattices to test. The noncyclic quotient has kernel
2Z², with classes s=(x mod 2)+2(t mod 2). The six cyclic ones are
s=ax+bt mod 4, for (a,b)=(1,0),(1,1),(1,2),(1,3),(0,1),(2,1).
Assign all 120 six-cycles to each of the four classes, pruning a
partial assignment only when a known face fails. The numbers of
fully valid assignments are respectively

    2Z²: 16
    cyclic (1,0),(1,1),(1,2),(1,3),(0,1),(2,1):
            0,    0,   16,    0,    0,   16.

No assignments from distinct surviving kernels are identified:
directed wiring symmetries have linear part (x,t)→(±x,t) and preserve
each of the three kernels. Within each kernel, quotient translations,
horizontal reflection, and reversal of all cyclic orders act on the
assignments. Each of the following six orbits has eight members.
In a successor word, its d-th digit (starting at 0) is the successor
of d. The four words are listed for s=0,1,2,3.

| Kernel | Representative | Orientation of its glide-free horizontal mirror |
|---|---|---|
| 2Z² | 123450 / 123450 / 243501 / 234510 | reverses |
| 2Z² | 123450 / 501234 / 140253 / 241530 | preserves |
| x+2t mod 4 | 123450 / 123450 / 234510 / 243501 | reverses |
| x+2t mod 4 | 134250 / 523401 / 520413 / 140253 | reverses |
| 2x+t mod 4 | 123450 / 251403 / 501234 / 130524 | preserves |
| 2x+t mod 4 | 123450 / 243501 / 123450 / 234510 | reverses |

In each case a representative mirror is x→1−x, t→t. In the quotient
its effects on s are s XOR 1, 1−s mod 4, and s+2 mod 4 respectively.
The stabilizer modulo the kernel translations consists of the identity
and this mirror, with the indicated orientation; after preserving the
Rule 30 gate only the kernel translations survive. Time reversal was
not included in the equivalence, as it reverses the causal arrows.

## Exact finite replay

The following enumerates the assignments and computes their orbit
representatives and orientation signs. Unknown arrival classes are
deferred; a complete trace is always checked by **integer**
displacement, not only color. Early returns to the same actual
vertex are forbidden.

~~~js
const D=[[-1,1],[0,1],[1,1],[1,-1],[0,-1],[-1,-1]], R=[];
function perm(a,b){
  if(!b.length){
    const r=[]; a.forEach((x,i)=>r[x]=a[(i+1)%6]); R.push(r); return;
  }
  for(const x of b) perm([...a,x],b.filter(y=>y!==x));
}
perm([0],[1,2,3,4,5]);
const mod=(x,m)=>((x%m)+m)%m;
function enumerate(K){
  const use=[],out=[];
  const next=Array.from({length:4},(_,s)=>D.map(([x,t])=>
    K ? mod(s+K[0]*x+K[1]*t,4) : (s^((x&1)+2*(t&1)))));
  function good(){
    for(let s=0;s<use.length;s++) for(let d=0;d<6;d++){
      let c=s,e=d,x=0,t=0,j=0;
      for(;j<4;j++){
        x+=D[e][0]; t+=D[e][1]; c=next[c][e];
        if(j<3 && !x && !t) return false;
        if(!use[c]) break;
        e=use[c][(e+3)%6];
      }
      if(j===4 && (x||t||e!==d)) return false;
    }
    return true;
  }
  function dfs(){
    if(use.length===4){out.push(use.map(x=>x.join("")).join("/"));return;}
    for(const r of R){use.push(r); if(good()) dfs(); use.pop();}
  }
  dfs(); return out;
}
function orbits(all,K){
  const seen=new Set(), out=[];
  for(const w of all) if(!seen.has(w)){
    const words=w.split("/").map(s=>[...s].map(Number));
    const orbit=new Set(), stabilizers=[];
    for(let h=0;h<4;h++) for(let refl=0;refl<2;refl++)
      for(let rev=0;rev<2;rev++){
        const f=refl?[2,1,0,5,4,3]:[0,1,2,3,4,5], yy=[];
        for(let s=0;s<4;s++){
          const j=K ? mod((K[0]===1&&refl?-s:s)+h,4) : s^h;
          const q=[]; for(let k=0;k<6;k++){
            const z=words[s][k];
            if(rev) q[f[z]]=f[k]; else q[f[k]]=f[z];
          }
          yy[j]=q.join("");
        }
        const y=yy.join("/");
        if(!all.includes(y)) throw Error("orbit closure");
        if(y===w) stabilizers.push([h,refl,rev]);
        orbit.add(y); seen.add(y);
      }
    out.push([w,orbit.size,stabilizers]);
  }
  return out;
}
for(const K of [null,[1,0],[1,1],[1,2],[1,3],[0,1],[2,1]]){
  const all=enumerate(K);
  console.log(K,all.length,orbits(all,K));
}
~~~
