# Negation invariance makes prime-power Schur matching local

[Euler's sign quotient](https://github.com/eliottcassidy2000/abstract-structures/commit/69dd70b105a29dce21b6e6eabfefd511690d9d99) turns a negation-invariant matching into an ordinary matching on opposite pairs, with each quotient triple lifting to exactly two orbit triples. His [immediate-growth obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/44a160e41d13a37813ea0489c89c1679c626ae03) shows no interaction between heights when s=1. Here is the exact band for arbitrary delay and the sharp symmetric count on the 3511 tower, complementing the [unsigned reserve theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/e3a0606911ec13af8e59903cb9fe0a7828b433f6/matrix-tournament/schur-short-route-index-two-reserve-towers.md).

## A finite vertical band

For an odd-order prime let s=v_p(2^ord_p(2)−1). Level k consists of additive order p^k; its sign labels are units modulo p^k up to multiplication by a signed power of 2. Reduction of labels to p^s is bijective for k>=s. In any Schur relation the largest additive order occurs at least twice (the p-adic valuation of a unique largest-order term cannot cancel). If the top level k and lower level j differ by r>=s, normalize to modulus p^k. The lower term is divisible by p^r and the two upper representatives are equal up to sign mod p^s, so they represent the **same** sign vertex. Thus every quotient edge has span at most s−1, including at the unstable bottom.

When the levels all lie in the stable tail, its local template is exactly stationary. For gap r<s, an edge is witnessed by a signed congruence A+B=p^r C modulo p^s, with C at the lower level. Necessity is reduction. For sufficiency choose lifts of A,C in the prescribed labels and take B=p^r C−A at height k; its reduction, hence stable class, is the prescribed one. For three terms at one level do the same with r=0. This gives an effective finite-state matching algorithm at any depth: sweep up the levels, keeping the occupancy mask on the last s−1 levels, then take any disjoint subset of edges with maximum at the new level. At level s and beyond the number of vertices per level is c=(p−1)p^(s−1)/(2 ord_p(2)). There are at most 2^((s−1)c) recurrent masks; for fixed p all transitions are finite and evaluation takes linear time in the number of levels. This is an algorithm, not an assertion about the eventual period of its optimal score.

## Exact answer for delay two and index two

Assume the order mod p is (p−1)/2 and odd, and s=2. For depth t let W=1+p(t−1). There is **exactly** a maximum of floor(W/3) disjoint triples in the sign quotient, or **2 floor(W/3)** orbit triples invariant under negation. In particular this applies to p=3511, of order 1755 and exact delay two.

The bottom has one sign vertex, and at every higher level sign vertices are indexed by phase u mod p using representative 1+pu mod p². This is because signed powers of 2 reduce bijectively onto F_p^× already at modulus p². There are two usable moves.

- **Within a level:** any three successive phases u,u+1,u+2 give the Schur relation (1+pu)+(1+p(u+2))=2(1+p(u+1)), and multiplication by 2 does not change the third phase. Thus pack any initial phase interval of length divisible by three.
- **One level down:** any two different upper phases u,v absorb any lower sign vertex. Choose a lower representative C with C=u−v mod p, possible since signed doubling covers all nonzero residues mod p. Set A=1+pu, B=pC−A at the upper level. Then −B=1+pv mod p², so the upper terms represent exactly u and v and the target is the chosen lower class. The bottom class is covered by the same argument.

For scheduling, write m_1=1 and m_k=p for k>=2. Let x_k be the number of triples using a pair from level k to absorb targets at level k−1; set x_1=0. For k=1,…,t−1 choose x_(k+1) to be the least residue of m_k−2x_k modulo 3. At the top use the same remainder rule but interpret the final x_(t+1) as unmatched vertices, not as a request to use a higher level. At each level reserve 2x_k vertices to look down and x_(k+1) to receive pairs from above, or to remain unmatched at the top. The rest form an initial run of phases of length divisible by 3. At the bottom this is feasible since x_1=0; higher up it uses at most six reserves and p>=7. Separate reserved labels are paired and the second move realizes every proposed absorption. At most two sign vertices remain unmatched and their number is necessarily W mod 3. The orbit packing is truly invariant because each used quotient triple lifts together with its negative and no quotient vertex occurs twice.

This contrasts with immediate growth at index two, where s=1 and every level has one sign vertex, so no nonempty symmetric packing exists at any depth. At delayed index two, enforcing negation loses at most one orbit triple relative to even the unrestricted counting upper bound floor(2W/3). In particular symmetry is no longer an extensive cost. The 3511 construction below independently replays 77,242 quotient triples at depths 1 through 12; no enumeration of p^12 residues is used.

```js
const p=3511n,P=p*p, pm=Number(p), h=1755;
function mod(a,m){return (a%m+m)%m}
function pow(a,b,m){let z=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)z=z*a%m;return z}
if(pow(2n,BigInt(h),P)!==1n||pow(2n,BigInt(h),P*p)===1n||
[3,5,13].some(q=>pow(2n,BigInt(h/q),p)===1n))throw Error("order/delay");
const phaseLift=new Map,invLift=new Map;let pow2=1n,inv=1n;for(let i=0;i<h;i++,pow2=pow2*2n%P,inv=inv*((P+1n)/2n)%P){
 phaseLift.set(pow2%p,pow2);phaseLift.set(mod(-pow2,p),mod(-pow2,P));
 invLift.set(pow2%p,inv);invLift.set(mod(-pow2,p),mod(-inv,P));
}
if(phaseLift.size!==3510)throw Error("residue coverage");
let total=0;
for(let t=1;t<=12;t++){
 const G=p**BigInt(t), X=Array(t+2).fill(0), V=[0,...Array.from({length:t},(_,i)=>i?pm:1)];
 for(let k=1;k<t;k++)X[k+1]=(V[k]-2*X[k])%3;
 X[t+1]=(V[t]-2*X[t])%3;
 const used=new Set;
 function check(a,b,c){if(mod(a+b-c,G)!==0n)throw Error("sum");for(let v of [a,b,c]){
  v=mod(v,G);let k=t;
  while(v%p===0n){if(!v)throw Error("zero");v/=p;k--}
  const key=[k,k===1?0:(mod(v*invLift.get(v%p),P)-1n)/p].join();
  if(used.has(key))throw Error("collision "+key);used.add(key);
 }total++}
 for(let k=1;k<=t;k++){
  const r=V[k]-2*X[k]-X[k+1], scale=p**BigInt(t-k);
  const unit=z=>1n+p*BigInt(z);
  if(r<0||r%3)throw Error("capacity");
  for(let i=0;i<r;i+=3)check(scale*unit(i),scale*unit(i+2),scale*2n*unit(i+1));
  if(k===1)continue;
  const lowerCount=V[k-1]-X[k], upperMod=p**BigInt(k);
  for(let i=0;i<X[k];i++){
   const u=r+2*i,v=u+1,w=lowerCount+i;
   const c=unit(w)*phaseLift.get(mod(BigInt(u-v),p)), a=unit(u),b=mod(p*c-a,upperMod);
   check(scale*a,scale*b,scale*p*c);
  }
 }
 const W=1+pm*(t-1);if(used.size!==3*Math.floor(W/3))throw Error("not sharp");
}
if(total!==77242)throw Error(total);
```
