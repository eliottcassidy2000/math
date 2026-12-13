# Removing the fixed simplex restores the seven sheets

For the rotational upper witnesses at p=9,777,541 and p=9,960,169 in the [two-rotation Chan–Pak window](https://github.com/eliottcassidy2000/math/commit/6951d9215c7dbfe498da4e963b5656c4088778e7), let X be the flag of transitive subsets, Q its C₇ quotient, and P the complement in Q of the image of the fixed locus. The [fixed-point calculation](https://github.com/eliottcassidy2000/math/commit/263af8c773760b3c49d84398732faa5ce0b46826) makes Q simply connected, but **P has a genuine seven-sheet universal cover and π₁(P)=C₇ in both examples**. Replacing the fixed locus then kills the same order-seven loop by two integrally different mechanisms.

## The restored cover and its filling

A nonidentity element of C₇ generates the rotation group. If it preserves a simplex, it fixes the simplex pointwise: a transitive tournament has a unique linear ordering. Its geometric fixed locus F is therefore the full simplex on the fixed vertices (one point or one edge here). Let Z be the induced flag on the moving vertices. There is an equivariant strong deformation retraction X−F → Z: make all fixed-vertex barycentric weights zero and renormalize the moving weights. The support of the projected point is a face of the original carrier, so the straight homotopy stays in X−F. As a result P retracts to Z/C₇, and the quotient on X−F is free. This argument applies to any prime-order tournament symmetry with moving vertices, independently of Hamilton path counts.

In both examples Z is simply connected. Trivialize the star of vertex A₀ in its edge presentation; directed transitive triangles with two already-trivial edges kill the third. The two rounds remove 63 and 15 further edges, exactly the 78 edges not in the star. The corresponding check on X also kills all generators. Quotienting X at a fixed vertex yields trivial π₁: a quotient edge loop based there can be lifted edge-by-edge and necessarily returns to that unique preimage. Thus X−F is the simply connected total space of the restored cover, whereas X→Q is not a covering. 

There is a concrete loop and filling triangle. A₀→A₁ projects to a loop in Z/C₇ whose lift ends one rotation away; it represents the generator of the deck group. A fixed vertex x is uniform to the bank, so {A₀,A₁,x} is a transitive triangle. Its two edges meeting x project to the same edge with cancelling boundary signs. The remaining boundary is the generator loop, up to sign. This distinguishes the actual branched flag quotient from the perfect-group finite transport in Alexander’s exterior, which cannot itself have a nontrivial cyclic quotient.

## Integral attachment and the relative Bockstein

Use R=Z/C₇⊂Q for the closed cellular pair. The inclusion R→P is a homotopy equivalence and therefore gives the same relative homology and cohomology in Q. Here are all nonzero **reduced** integral groups; an entry j:G means group G in degree j.

| p | R, punctured quotient model | Q, filled quotient | (Q,R) |
|---:|---|---|---|
| 9,777,541 | 1:Z/7; 3:Z²; 4:Z | 2:Z²; 3:Z²; 4:Z | 2:Z² |
| 9,960,169 | 1:Z/7; 3:Z | 3:Z; 4:Z | 2:Z/7; 3:Z; 4:Z² |

At 9,777,541 the boundary onto the killed loop is reduction modulo seven along a primitive coordinate of a free group: H₂(Q)=Z² injects in H₂(Q,R)=Z² with index seven. (After an integral basis change any surjection Z²→Z/7 is a unit multiple of one coordinate.) The inclusion of the punctured quotient is an isomorphism on H₃ and H₄. The cofiber Q/R is simply connected and has just free H₂=Z², so Hurewicz representatives and Whitehead give Q/R≃S²∨S².

At 9,960,169 the boundary H₂(Q,R)→H₁(R) is an isomorphism Z/7→Z/7; the filling triangle itself represents a class of order seven. The inclusion H₃(R)→H₃(Q) is zero: the next map H₃(Q)→H₃(Q,R) surjects and both groups are Z. This relative cofiber is *not* the mapping cone of the quotient map X→Q, which is the separate [degree-four Moore phenomenon](https://github.com/eliottcassidy2000/math/commit/930f4b9db6940cece857efa3e5db3b8150929a48).

Equivalently, let u generate H¹(R;F₇), and δu be its connecting class in H²(Q,R;F₇). Since H¹(Q;F₇)=0, δu is nonzero in both examples. At 9,777,541 it lifts integrally and its mod-seven Bockstein is zero. At 9,960,169, integral H²(Q,R)=0 and the coefficient connecting map sends δu to the order-seven summand of H³(Q,R;Z). Reduction does not kill that summand (there is no 49-torsion), so the mod-seven Bockstein is nonzero. This is a relative difference invisible both to first homology after filling and to mod-two calculations. The coefficient argument uses the [Bockstein exact sequence](https://pi.math.cornell.edu/~hatcher/AT/AT-doublepage.pdf#page=156).

## Exact integer replay

Each simplex is oriented by its transitive order. Quotient boundary columns add signed contributions of all faces identified with the same orbit. For the relative pair, drop the rows and columns of the all-moving subcomplex. The check cancels each ±1 pivot by integer column operations and removes its pivot row, leaving a possibly empty residual. Every nonempty residual here has rank one, tested by the proportionality of integer columns. Its only nonzero Smith factor is the gcd of its entries. The torsion of coker ∂_(j+1) is exactly that of H_j because im ∂_j is free. Thus this determines integral homology at all primes, not just the characteristics sampled in earlier checks.

```js

function build(A,quot,free){
 if(free)A=A.slice(0,14).map(x=>x&16383);
 const F=(1<<A.length)-1, faces=Array.from({length:A.length+1},()=>[]), top=new Int8Array(F+1).fill(-1);
 top[0]=0;
 const shift=(s,k)=>{const r=(1<<7)-1,a=s&r,b=(s>>7)&r,sp=x=>((x<<k)|(x>>(7-k)))&r;
 return (s&~16383)|sp(a)|(sp(b)<<7);};
 const canon=s=>!quot?s:Math.min(...[0,1,2,3,4,5,6].map(k=>shift(s,k)));
 const pop=s=>{let c=0;for(;s;s&=s-1)c++;return c};
 for(let s=1;s<=F;s++)for(let t=s;t;t&=t-1){const b=t&-t,i=31-Math.clz32(b);if(top[s^b]>=0&&(A[i]&(s^b))===(s^b)){top[s]=i;if(canon(s)===s)faces[pop(s)-1].push(s);break;}}
 while(faces.at(-1).length===0)faces.pop();
 const mats=faces.map((fs,d)=>{
  if(d===0)return fs.map(()=>new Map());
  const ix=new Map(faces[d-1].map((s,i)=>[s,i]));
  return fs.map(s=>{const c=new Map();let t=s,sign=1;while(t){
   const b=1<<top[t],i=ix.get(canon(s^b));c.set(i,(c.get(i)||0)+sign);
   sign=-sign;t^=b;
  }return c;});
 });
 const star=new Set();for(let i=1;i<A.length;i++)star.add(1|1<<i);
 const topof=n=>faces[n];
 function kill(){
  let K=new Set(star),hist=[];
  while(true){let M=new Set();
   for(const t of faces[2]){let l=[];for(let s=t;s;s&=s-1){let e=t^(s&-s);if(!K.has(e))l.push(e);}
   if(l.length===1)M.add(l[0]);}if(!M.size)break;for(let x of M)K.add(x);hist.push(M.size);
  }
  return hist.concat([faces[1].length-K.size]);
 }
 return {mats,dims:faces.map(f=>f.length),triangularKill:quot?null:kill(),faces,top,canon};
}

const {integral,relative}=(()=>{
function integral({mats,dims}){
 const reduce=mat0=>{
  let mat=mat0.map(c=>new Map([...c].filter(([,v])=>v).map(([i,v])=>[i,BigInt(v)])));
  let rank=0;
  while(true){
    let col=-1,row=-1,val=0n,weight=Infinity;
    for(let c=0;c<mat.length;c++)if(mat[c].size<weight)for(const [r,v] of mat[c])if(v===1n||v===-1n){col=c;row=r;val=v;weight=mat[c].size;break;}
    if(col<0)break;
    const C=mat[col];mat[col]=mat.at(-1);mat.pop();
    for(const D of mat){const w=D.get(row);if(!w)continue;D.delete(row);const z=w*val;
     for(const [r,v] of C)if(r!==row){const a=(D.get(r)||0n)-z*v;if(a)D.set(r,a);else D.delete(r);}}
    rank++;
  }
  return {rank,nonzero:mat.filter(c=>c.size).map(c=>[...c].map(([i,v])=>[i,v]))};
 };
 const R=mats.map(reduce);
 const r=R.map(v=>v.rank+(v.nonzero.length?1:0));
 return {dims,h:dims.map((d,i)=>d-r[i]-(r[i+1]||0)),R};
}
function relative(c, test){
 const z=c.faces.map(f=>f.map((s,i)=>test(s)?i:-1).filter(i=>i>=0)), idx=z.map(f=>new Map(f.map((i,j)=>[i,j])));
 const mats=z.map((f,d)=>f.map(j=>new Map([...c.mats[d][j]].filter(([i])=>idx[d-1]?.has(i)).map(([i,v])=>[idx[d-1].get(i),v]))));
 return {mats,dims:z.map(o=>o.length)};
}
return {integral,relative};})();
const A=[[16526,16668,16952,17520,18529,20547,24583,1918,3709,7291,14455,12527,8671,959,16256],[24470,32556,32472,32177,31714,30661,28555,6402,12804,9352,2448,4896,9792,3201,49024,16383]];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function inspect(c){
 const rr=integral(c), ts=[];
 rr.R.forEach(({nonzero},d)=>{
  if(!nonzero.length)return;
  const first=new Map(nonzero[0]),i=nonzero[0][0][0],a=first.get(i);
  let g=0n;for(const next of nonzero){
   const col=new Map(next),b=col.get(i)||0n;
   for(const j of new Set([...first.keys(),...col.keys()]))
    if(a*(col.get(j)||0n)!==b*(first.get(j)||0n))throw Error("residual rank exceeds one");
   for(const [,x] of next)g=gcd(g,x);
  }if(g!==1n)ts.push([d-1,Number(g)]);
 });
 return [rr.h,ts];
}
const h=(free,t)=>[free,t], result=A.map(m=>{
 const core=build(m,false,true),full=build(m,false,false);
 if(core.triangularKill.join()!=="63,15,0"||full.triangularKill.at(-1)!==0)throw Error("nontrivial edge generator");
 const q=build(m,true,false);
 return [inspect(build(m,true,true)),inspect(q),inspect(relative(q,s=>s>>14))];
});
const expected=[
 [h([1,0,0,2,1,0,0,0],[[1,7]]),h([1,0,2,2,1,0,0,0],[]),h([0,0,2,0,0,0,0,0],[])],
 [h([1,0,0,1,0,0,0],[[1,7]]),h([1,0,0,1,1,0,0,0],[]),h([0,0,0,1,2,0,0,0],[[2,7]])]
];
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error("integral table");
console.log(result);
```
