# Two extra pages: quotient occupancy forces a split

Work in the [registered odd-abelian difference-mask chart](https://github.com/eliottcassidy2000/math/blob/972b92a79c3bf312393a3b26427654f0705773d6/research/hardy_erdos600_odd_group_book_excess_rigidity_20261213.md), not unrestricted Erdős #600. Let S be a proper symmetric mask containing 0. Assume every value outside S has at most two ordered representations as a sum of two elements of S. Start with any nontrivial subgroup U contained in S. The [composite-group reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/7db603213bb93274116047e2092d9ef86115128f/matrix-tournament/erdos600-odd-prime-book-excess-square-root.md) defines P as the union of full U-cosets. It is a subgroup: adding two full cosets gives at least |U|≥3 representations everywhere on their sum coset. Every P-coset other than P is empty or singleton: if it had two selected points and a hole, the two points paired with P give four ordered representations there.

Let Q=G/P have order q and let T⊂Q, of size t, comprise the occupied cosets. Represent each nonzero element u of T by its unique point f(u) in S, and take f(0)=0. At a hole in an occupied nonzero coset the single representative paired with P already uses both allowed representations. Consequently f(a+b)=f(a)+f(b) whenever a,b,a+b all lie in T. If a+b=0 this instead follows from symmetry. P depends on the initial choice of U: the union of two coordinate axes in an odd direct product can give either axis as P.

## Occupancy gap

If 4t>3q, or if q is prime and 3t>2q+1, then T=Q and f is a group-homomorphic section of G→Q. In particular, a nonsplit extension cannot have that occupancy. Conversely every section gives S=P∪f(Q) with excess exactly two: at any outside point the only sums come from its unique nonzero quotient representative and a kernel element, in either order. This converse requires P nontrivial and proper.

For the proof, fix x in Q and put W=T∩(T−x). On W join b,d if d−b belongs to T. Along each edge the partial addition law gives f(b+x)−f(b)=f(d+x)−f(d). If 4t>3q, any b,d∈W have a common possible connector e, by intersecting the four translates of T specified by e,e+x,e−b,e−d∈T. If q is prime, a disconnected W has a partition A,B into two nonempty sides with B−A disjoint from T. [Cauchy–Davenport](https://doi.org/10.1112/jlms/s1-10.37.30) implies q−t≥|W|−1≥2t−q−1, which contradicts 3t>2q+1. Thus in either case the derivative defines a single F(x). For any x,y there exists b with b,b+x,b+x+y all in T (since t>2q/3). Telescoping shows F(x+y)=F(x)+F(y). It is a section and agrees with f by taking b=0 when x belongs to T.

If there were an empty coset x, at least 2t−q ordered pairs of T would sum to x. Their images under F all sum to the same outside point F(x), contrary to the cap two. Indeed 2t−q>2 for q≥7 under either hypothesis; for q=3 or 5 the threshold and odd cardinality of T already force t=q. This proves fullness, not merely the existence of a section.

For instance Z/9 and (Z/3)^2 both have a kernel and quotient of order three. In Z/9 an excess-two mask containing the kernel cannot occupy any other coset: symmetry would fill both, forcing a section. In (Z/3)^2 the union of the two axes occupies all three cosets, with excess two. This separates group extension data from order and quotient data.

## Replay

18,221 masks with a nontrivial cyclic subgroup were checked in the carriers below, including 635 with excess at most two. For the 136 satisfying an occupancy hypothesis the full quotient and homomorphic section were checked directly. Run in Node.

```js
function run(mods){
  const m=mods.reduce((x,y)=>x*y,1);
  const add=(a,b)=>{let x=0,k=1;for(const d of mods){x+=((a%d+b%d)%d)*k;a=Math.floor(a/d);b=Math.floor(b/d);k*=d;}return x};
  const g=Array.from({length:m},(_,i)=>i);
  const neg=g.map(x=>g.find(y=>add(x,y)===0));
  const pairs=g.filter(x=>x<neg[x]);
  const cycles=g.map(x=>{const a=[0];for(let y=x;y!==0;y=add(y,x))a.push(y);return a});
  let examined=0,passed=0,forced=0,full=0;
  for(let mask=0;mask<(1<<pairs.length)-1;mask++){
    const S=new Set([0]);for(let i=0;i<pairs.length;i++)if(mask>>i&1){S.add(pairs[i]);S.add(neg[pairs[i]])}
    const U=cycles.find(a=>a.length>1&&a.every(y=>S.has(y)));
    if(!U)continue;examined++;
    const r=new Uint8Array(m);for(const a of S)for(const b of S)r[add(a,b)]++;
    if(g.some(x=>!S.has(x)&&r[x]>2))continue;passed++;
    const P=new Set(g.filter(x=>U.every(y=>S.has(add(x,y)))));
    for(const a of P)for(const b of P)if(!P.has(add(a,b)))throw Error("not subgroup");
    const coset=g.map(x=>Math.min(...Array.from(P,y=>add(x,y))));
    const Q=g.filter(x=>x===coset[x]), q=Q.length;
    const f=new Map([[0,0]]);
    for(const x of S)if(!P.has(x)){const t=coset[x];if(f.has(t))throw Error("duplicate");f.set(t,x)}
    const t=f.size, prime=!Array.from({length:q-2},(_,i)=>i+2).some(d=>q%d===0);
    if(t===q) full++;
    if(!(4*t>3*q || prime&&3*t>2*q+1))continue;
    forced++; if(t!==q)throw Error("dense but not full");
    const F=Q.map(x=>{
      const V=new Set();
      for(const a of f.values())for(const b of f.values()){const z=add(a,neg[b]);if(coset[z]===x)V.add(z);}
      if(V.size!==1)throw Error("not well-defined");
      return [...V][0];
    });
    for(const a of Q)for(const b of Q)
      if(add(F[Q.indexOf(a)],F[Q.indexOf(b)])!==F[Q.indexOf(coset[add(a,b)])])throw Error("section");
  }
  return {mods,examined,passed,forced,full};
}
console.log(JSON.stringify([...Array.from({length:12},(_,i)=>[2*i+3]),[3,3],[3,5],[3,7],[3,9],[3,3,3]].map(run)));
```
