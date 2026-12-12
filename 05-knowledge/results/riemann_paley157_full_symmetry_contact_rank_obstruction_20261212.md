# The 26-symmetry Paley root pays one extra unit of contact rank

At 157 labels the minimum contact rank of a Paley sixth root is three. That minimum can retain the order-13 multiplier group, but **adding inversion raises the minimum rank to four**. Two contacts still suffice. Both ends are realized by literal graph matrices. Moreover 26 is the maximum size of the *full* graph automorphism group of a root, not just the affine maximum.

## Which rank survives inversion?

Keep the three physical rotation components from [the rank/contact frontier](https://github.com/eliottcassidy2000/math/commit/14d960443618ed76e93e71da08121092299b6c35). Multiplication by 4, of order 26 on the physical line, preserves each component. Its square, multiplication by 16, generates the odd order-13 group H, and inversion is J=-1 on the physical line. In each rotation component its H-fixed space is a two-dimensional symplectic plane over K=F₄, and J on this plane has one length-two chain. These assertions are checked by constructing the three literal fixed projectors and normalized pairs, not by assuming a choice of basis equivariant under J. The orthogonal complement of the fixed spaces is invariant under every root commuting with H; this follows from the averaging projector for the odd group.

Write N=J+I. Across two fixed planes, any map commuting with N is a scalar over K[ε]/ε², with ε acting as N. If the scalar reduces to something nonzero mod ε, the map has K-rank two. All rank-one maps vanish in that reduction. Thus for any sixth root commuting with both H and J, its reduction to the three one-dimensional residue spaces still has sixth power λ, so has irreducible cubic characteristic polynomial X³+λ². In particular the reduced contact graph is connected: any component of size less than three would carry an operator with this minimal polynomial but insufficient dimension. It follows that at least two physical intercomponent maps have rank at least two, even if other ranks are contributed by the nontrivial H-characters. This rules out total rank three at symmetry 26.

For a fixed basis of the three planes compatible with N and with the symplectic form, the entire six-dimensional fixed-plane root is

    R = [[D, 0], [E, D]],

where D is symmetric with characteristic polynomial X³+λ² and E is symmetric with zero diagonal. Indeed the paired form requires these matrix conditions, and every such lift is a sixth root: its cube is λ²I mod ε, and its square as a cube kills the first-order error. Out of 4⁶ symmetric D, there are 60 choices, **36 with path support and 24 with triangle support** (finite replay). The 64 possible E are free. On the fixed planes alone the contact-rank census is:

| Contacts | Sum of ranks | Number of fixed-plane lifts |
|---:|---:|---:|
| 2 | 4 | 576 |
| 3 | 5 | 1728 |
| 3 | 6 | 1536 |

These counts are in the fixed-plane layer, not a count of the whole physical fiber.

## Two complete labeled constructions

On the H-fixed summand take three pairs (e_i,f_i), f_i=N e_i, normalized by b(e_i,f_i)=1. For order 26 use the symmetric path matrix D from [the frontier](https://github.com/eliottcassidy2000/math/commit/14d960443618ed76e93e71da08121092299b6c35) on both e and f coordinates. For order 13 only, use the weighted three-cycle on e and its transpose on f; these give K-rank one on each intercomponent contact.

For both constructions, use the same root on the orthogonal complement, preserving each rotation component. Let M be multiplication by 16 on the physical line. On this complement each M-eigenvalue is a nontrivial 13th root. Write T for the step-sum ±{1,2,4,5} in M, C for the step-sum ±{1,3,4}. The [13-label identities](https://github.com/eliottcassidy2000/math/commit/0de8cc7fbc1e6a94c7a56ca72abb44a795d9435b) give C²+C+I=0 and T⁶=C+I. Since A acts as scalar λ, C+A is an idempotent; the root on the complement is

    (I+C+A) T² + (C+A) T.

It uses T² where C=A and T where C=A+I. All terms preserve rotation components and commute with the whole multiplier group. The symmetric group-algebra step sums are alternating for the symplectic form: b(x,M^j x)=b(x,M^(−j) x). This proves that the internal part is alternating, not merely self-adjoint. The replay checks the entire binary root, its sixth power on all labels, and equivariance under 4 or 16 respectively.

## Why these automorphism counts are full

A permutation automorphism of a root commutes with its sixth power and hence is an automorphism of Paley(157). That Paley graph is transitive on its prime number of vertices and is not complete or empty, so its group is not doubly transitive. By [Burnside's prime-degree theorem, Müller’s proof](https://arxiv.org/abs/math/0310200), the group has a normal regular group of order 157. The literal translations already have that order, hence are this normal subgroup. Its normalizer consists of the usual affine permutations of the physical prime line, and precisely the square multipliers preserve the Paley adjacency. Consequently there are no extra non-affine automorphisms to check for the roots. The [multiplier bound](https://github.com/eliottcassidy2000/math/commit/d8ca3f79f82410c9cb33f081cc5666f3b909f997) makes order 26 the global maximum here (also [obtained independently by Gauss](https://github.com/eliottcassidy2000/math/commit/269e2df22584caf75cb80669f380bce5d7eeaa53)). It is attained by the path; the triangle has order exactly 13, since it contains H but cannot contain J, and the only possible order-26 group containing H is centered at its fixed point 0.

| Largest imposed multiplier subgroup | Minimum contacts | Minimum total rank |
|---:|---:|---:|
| 13 | 2 | 3 |
| 26 | 2 | 4 |

The contact minimum at 13 need not be attained by the rank-three triangle; the order-26 path is also a valid order-13-equivariant root when one only imposes that subgroup.

## Three archive prompts

- [Fixed sibling noise and the forced codeword](https://github.com/eliottcassidy2000/math/commit/487f633e9edcfea84cea507de63f81e840c6ee1b): a constraint on the distinguished invariant direction changes a minimum. Here the quotient is distinguished by the involution, not by a factor-vote decoder.
- [The graph-power Wieferich clock](https://github.com/eliottcassidy2000/math/commit/c7ea8be8f9db6668526e067368711eeb7a89373c): one extra digit can matter even when the support is unchanged. Here reducing mod ε distinguishes rank-one ghost contacts from contacts that actually carry the cubic.
- [Five-change wheel obstructions](https://github.com/eliottcassidy2000/math/commit/253fce9f8062906a3848644b3e54dd68711c81d3): satisfying a restricted edit budget and satisfying an unrestricted one are different problems. The obstruction here is global **within equivariant roots**, not merely near a reference root.

## Replay (Node.js)

```js
const n=157,N=(1n<<157n)-1n,B=i=>1n<<BigInt(i);
const unit=Array.from({length:n},(_,i)=>B(i));
const xor=L=>L.reduce((a,b)=>a^b,0n);
function wt(x){let h=0;for(;x;x&=x-1n)h++;return h;}
function dot(x,y){return wt(x&y)%2;}
function mul(x,y){let z=0n;for(let i=0;i<n;i++){
 if(y&1n)z^=x;y>>=1n;x=((x<<1n)&N)|(x>>156n);
}return z;}
const P=[1,3,9].map(a=>{let x=a,u=0n;do{u^=B(x);x=x*2%n;}while(x!==a);return u;});
const A=unit.slice(1).reduce((s,_,i)=>s|B((i+1)*(i+1)%n),0n);
function assert(x){if(!x)throw Error("verification");}
assert(xor(P)===(N^1n));
P.forEach((p,i)=>P.forEach((q,j)=>assert(mul(p,q)===(i===j?p:0n))));
assert(mul(A,A)===(A^(N^1n)));
const a=x=>mul(A,x);
const b=(x,y)=>{const t=dot(x,y);return (dot(x,a(y))^t)|(2*t);};
function scale(k,x){return k===0?0n:k===1?x:k===2?a(x):(a(x)^x);}

const perm=(x,m)=>{let z=0n;for(let i=0;i<n;i++)if(x&B(i))z|=B(i*m%n);return z;};
const mod=x=>(x%13+13)%13;
const pow=Array(13).fill(1);for(let i=1;i<13;i++)pow[i]=pow[i-1]*16%n;
assert(new Set(pow).size===13&&pow[12]*16%n===1);
const S=(x,steps)=>xor(steps.map(j=>perm(x,pow[mod(j)])));
const all=[...Array(13).keys()], tsteps=[-5,-4,-2,-1,1,2,4,5], qsteps=[-4,-3,-1,1,3,4];
const fixed=x=>S(x,all), T=x=>S(x,tsteps), C=x=>S(x,qsteps), J=x=>perm(x,156);
const F=P.map(p=>{
 const L=unit.map(v=>fixed(mul(p,v)));
 const e0=L.find(x=>b(x,x^J(x))!==0);assert(e0!==undefined);
 const g=b(e0,e0^J(e0));
 const e=scale(g,e0), f=e^J(e);
 assert(b(e,f)===1&&J(f)===f);
 assert(L.every(x=>x===(scale(b(x,f),e)^scale(b(x,e),f))));
 return [e,f];
});
const path=[[1,1,0],[1,2,1],[0,1,3]],tri=[[0,0,3],[1,0,0],[0,1,0]];
function build(outer,dual,m){
 const R=unit.map(v=>{
  const w=v^(dot(v,N)?N:0n),u=w^fixed(w);
  const s=T(u), h=T(s), Cu=x=>C(x)^a(x);
  let y=h^Cu(h)^Cu(s);
  const c=F.map(x=>b(v,x[1])),d=F.map(x=>b(v,x[0]));
  for(let i=0;i<3;i++)for(let j=0;j<3;j++){
   y^=scale(c[j],scale(outer[i][j],F[i][0]));
   y^=scale(d[j],scale(dual?outer[j][i]:outer[i][j],F[i][1]));
  }
  return y;
 });
 for(let i=0;i<n;i++)assert(perm(R[i],m)===R[i*m%n]);
 const act=x=>{let z=0n;for(let i=0;i<n;i++)if(x&B(i))z^=R[i];return z;};
 assert(act(N)===0n);
 for(let i=0;i<n;i++){
  assert(!(R[i]&B(i)));
  for(let j=0;j<i;j++)assert(((R[i]>>BigInt(j))&1n)===((R[j]>>BigInt(i))&1n));
  let q=B(i);for(let k=0;k<6;k++)q=act(q);assert(q===a(B(i)));
 }
 function rank(X){
  const D=Array(n).fill(0n);let r=0;
  for(let x of X)for(let i=0;i<n;i++)if(x&B(i)){
   if(D[i])x^=D[i];else{D[i]=x;r++;break;}
  }
  return r;
 }
 const contacts=P.map(p=>P.map(q=>rank(unit.map(v=>mul(p,act(mul(q,v)))))/2));
 return {contacts,degrees:[Math.min(...R.map(wt)),Math.max(...R.map(wt))]};
}

const x=build(path,false,4),y=build(tri,true,16);
assert(JSON.stringify(x.contacts)===JSON.stringify([[26,2,0],[2,26,2],[0,2,26]]));
assert(JSON.stringify(y.contacts)===JSON.stringify([[24,1,1],[1,24,1],[1,1,24]]));
console.log({x,y});

function m4(a,b){let r=0;for(;b;b>>=1){if(b&1)r^=a;a=(a<<1)^((a&2)?7:0);}return r;}
const Q={};
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let z=0;z<4;z++){
 const tr=a^b^c, c2=m4(a,b)^m4(a,c)^m4(b,c)^m4(x,x)^m4(y,y)^m4(z,z),
 det=m4(m4(a,b),c)^m4(a,m4(z,z))^m4(b,m4(y,y))^m4(c,m4(x,x));
 if(tr===0&&c2===0&&det===3){const w=+(x!==0)+ +(y!==0)+ +(z!==0);Q[w]=(Q[w]||0)+1;}
}
assert(JSON.stringify(Q)===JSON.stringify({2:36,3:24}));
console.log(Q);
```
