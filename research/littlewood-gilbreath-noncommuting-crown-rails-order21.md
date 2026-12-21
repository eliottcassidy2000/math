# Noncommuting exact-two crown rails: the order-21 twisted seam

The [two-rail abelian converse](./shannon-crown-parallelogram-independent-odd-rails-rigidity.md) and its [all-dimensional extension](https://github.com/eliottcassidy2000/math/blob/9079faa648b93f32bbd09ad1e8388dcb25648008/research/littlewood-gilbreath-odd-crown-cube-all-rail-rigidity-and-stabilizers.md) require an internal direct product in the abelian case. Without commutativity, the correct two-rail requirement is an **exact ordered factorization**, and the two orders can produce inequivalent affine seeds.

## Two rails in any finite odd group

Let G be any finite group of odd order. Let A=(1+a)(1+b) in the integral group ring, with four distinct support labels. Write inversion of support as a superscript minus, J for the all-group sum, and 1 for the identity. Then the following are equivalent:

* A^- B=2(J-1) for a binary support B disjoint from A.
* With K=<a> and H=<b>, G=KH and K∩H={1}.

The second condition is exact factorization as sets; it does not assert that the factors commute or either is normal. For existence, each cyclic subgroup has a signed alternating series S_a=1-a^-1+a^-2-... with (1+a^-1)S_a=2. The unique solution is S=S_a S_b, B=(J-S)/2. Every group element has exactly one expression as a power of a times a power of b, so S is a sign vector. On the four support labels of A the signs are +1, ensuring disjointness. The noncommutative order is important: A^-=(1+b^-1)(1+a^-1). Each left translate of the rectangle contributes to the count at i,j according to the group difference i^-1 j.

For necessity put S=J-2B and U=(1+a^-1)S/2=S_b. The support of U is H and its sum is 1. On a left K-orbit, consecutive S signs flip where U vanishes and agree where U is ±1. A whole odd orbit cannot miss H. The spacings between its H-positions are odd because they are cosets of K∩H in the cyclic group K. Thus U is constant between successive H-positions on every such orbit. Left translation by K∩H preserves U, so its order divides the augmentation 1. The intersection is trivial. Occupation of every left K-orbit gives KH=G.

For more factors the ordered product construction remains sufficient whenever the ordered product of the cyclic subgroups is bijective. The sign peeling also proves the converse if all proper ordered suffix products are subgroups: their product maps have uniform odd fibers by induction, so the peeled sign is nonzero on the whole suffix subgroup. No assertion is made about a general nonabelian tuple lacking that subgroup condition.

## Exact classification for the semidirect group of order 21

Take a of order 7, b of order 3, and b a b^-1=a². In coordinates (i,j)=a^i b^j:
```
(i,j) (k,l) = (i+2^j k mod 7, j+l mod 3).
```
For the ordered rails (a,b), A={(0,0),(1,0),(0,1),(1,1)}. B consists of the coordinates with odd sum of least negative exponents, explicitly
```
(2,0),(4,0),(6,0),(2,1),(4,1),(6,1),(0,2),(1,2),(3,2),(5,2).
```
The 21 left translates yield exact-two counts on 21 labels and are rank-optimal. Swapping rails replaces ab by ba and gives another rank-optimal factorization, in a **different affine orbit**.

Here affine operations mean left translation followed by a group automorphism (equivalently the opposite order with a changed translating element). Every automorphism sends a to a^u, u nonzero mod 7, and b to a^v b. Indeed the unique subgroup of order 7 is preserved, and the action by 2 prevents an automorphism inducing inversion on the order-3 quotient. This gives 42 automorphisms. In the two occupied quotient layers, compare the unordered a-directions of the two pairs. For (a,b) they are equal; for (b,a) they are {±1} and {±2}. Affine operations scale both by the same unit, so equality cannot change.

Each order of the subgroup sizes is transitive under affine operations. Automorphisms scale the order-7 generator and change the order-3 subgroup freely. Reversing the first generator translates A on the left. Reversing the final generator translates A on the right, an affine operation because conjugation is a group automorphism. These allow both order-3 phases. For either seed, an affine stabilizer element must have zero shift in the order-3 quotient (it fixes the occupied set {0,1}). Its affine action on the first two-point layer has just two possible permutations; for each, the other layer forces a unique v. Both choices are feasible. Thus the stabilizer has size 2 and each orbit has 21·42/2=441 sets, or 21 translation classes. There are **882 distinct affine-generated seeds in two orbits**, and **42 translation classes**. In contrast, substituting an abelian product makes the two orders of a given pair identical. The ordered rails here carry real asymmetry, not just a renaming.

## Exhaustive check on the order-21 group

Encode (i,j) as i+7j. The code checks every ordered pair of nonidentity elements, the exact group difference counts for every valid seed, and the asserted orbit decomposition.

```js
console.log((()=>{
const N=21,pow=[1,2,4];
const mul=(x,y)=>{const j=Math.floor(x/7),l=Math.floor(y/7);return (x%7+pow[j]*(y%7))%7+7*((j+l)%3);};
const ids=[...Array(N).keys()], inv=ids.map(x=>ids.find(y=>mul(x,y)===0));
const cyclic=x=>{const r=[0];let y=x;while(y){r.push(y);y=mul(y,x);}return r;};
const R=ids.map(cyclic), Asets=new Map(),pairs=[0,0];
const enc=a=>a.reduce((s,x)=>s|1<<x,0),dec=a=>ids.filter(x=>a>>x&1);
const aut=[];
for(let i=1;i<7;i++)for(let j=0;j<7;j++){
 const a=R[i],b=R[j+7];aut.push(ids.map(x=>mul(a[x%7],b[Math.floor(x/7)])));
}
for(let a=1;a<N;a++)for(let b=1;b<N;b++){
 const S=new Int8Array(N),H=R[a],K=R[b];
 for(let i=0;i<H.length;i++)for(let j=0;j<K.length;j++)S[mul(H[(H.length-i)%H.length],K[(K.length-j)%K.length])]+=(-1)**(i+j);
 const distinct=new Set(H.flatMap(i=>K.map(j=>mul(i,j)))).size===N&&H.length*K.length===N;
 if(S.every(x=>Math.abs(x)===1)!==distinct)throw Error([a,b]);
 if(!distinct)continue;
 pairs[H.length===7?0:1]++;
 const A=[0,a,b,mul(a,b)],B=ids.filter(x=>S[x]===-1),cnt=new Uint8Array(N);
 for(const x of A)for(const y of B)cnt[mul(inv[x],y)]++;
 if(cnt.some((x,i)=>x!==2*Number(i!==0)))throw Error('bad');
 Asets.set(enc(A),{A,B,a,b});
}
const move=(A,x)=>enc(A.map(y=>mul(x,y)));
const cover=new Set(),orb=[],trans=new Set();
for(const row of Asets.values()){
 const a=row.A, tr=Math.min(...ids.map(t=>move(a,t)));trans.add(tr);
 if(cover.has(enc(a)))continue;
 const v=new Set();for(const g of aut)for(const t of ids)v.add(move(a.map(x=>g[x]),t));
 for(const m of v)cover.add(m);
 orb.push([row.a,row.b,v.size,[...v].filter(x=>x&1).length]);
}
let st=[0,1,7,mul(1,7)],z=Asets.get(enc(st));
return {pairs,withIdentity:Asets.size,translation:trans.size,actual:cover.size,affineOrbits:orb,base:z};
})());
```

All of these are formal arithmetic seam constructions. They do not assert a new actual-prime pattern or a rank-free height reset.
