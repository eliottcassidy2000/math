# A seven-phase clock can preserve negation at the signed upper bound

The [71–239 rectangle theorem](https://github.com/eliottcassidy2000/math/commit/b222766673dfd9fb79219ed2b06e8f7468c26470) computes the unconstrained optimum using a large remainder corner. The [independent signed grid](https://github.com/eliottcassidy2000/math/commit/6bce3dac9a67ac9b8b00ec8fc44acdfec83a286f) keeps negation, but with just one relative phase. Combining it with the [phase rail](https://github.com/eliottcassidy2000/math/commit/439131ce0fa46113f08d05903863f2d19ac71a9f) gives a signed formula at **every** coupled depth. The [orbit sign criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/69dd70b105a29dce21b6e6eabfefd511690d9d99) identifies the right upper bound.

**Theorem.** For index-two odd clocks at two primes with immediate order growth, assume the local orders have constant common gcd c≡1 mod 3 throughout the depth rectangle. Then at positive depths a,b the exact maximum number of Schur triples invariant under simultaneous negation is
```
2 floor((a+b+2cab)/3).
```
In particular for 71ᵃ·239ᵇ it is 2 floor((a+b+14ab)/3). This agrees with the unrestricted optimum unless a+b+14ab≡2 mod 3, in which case it costs precisely one triple. Pure axes are excluded from this signed theorem.

## How to remove the shared phases while keeping the sign

Represent a mixed sign-quotient orbit by a phase t modulo c and one relative sign σ. Fixing units u,v of the two additive heights, a representative is (u,σ2^t v). Indeed simultaneous doubling translates each local exponent by the same amount, and the required exponent congruences are soluble exactly when their difference agrees mod c. Global negation cancels the two absolute signs and leaves the relative sign.

The relation
```
(u,σ2^t v) + (u,−σ2^(t+1)v) = (2u,−σ2^t v)
```
uses sign-quotient reads (t,σ), (t+1,−σ), and (t−1,−σ) (normalize the last entry by dividing by 2). Using both σ gives two disjoint sign-quotient triples covering both signs on each of the three phase columns t−1,t,t+1. Partition phases 1,…,c−1 into these consecutive triples. Leave the phase-zero pair in each cell untouched.

## Why the residual phase-zero grid behaves independently

Now use the donor-to-target rule of the independent signed grid. If one coordinate drops in height, choose both entries in the unchanged coordinate to be half its target. Choose a term in the changing coordinate with designated high height and local exponent matching that half mod c; the other term is the target minus the first. Reducing at the changing prime, the latter is the negative of the first, so it has opposite sign and the same exponent mod c. This last inference is valid because c divides the order already modulo that prime, by the constant-gcd hypothesis. The two donor orbits are therefore exactly the two phase-zero relative signs. An axis target is covered in the same way, with zero in the changing coordinate. Targets at an interior point are prescribed phase-zero representatives, not independently chosen phases. This is what the shared-phase register must keep.

The independent strip and corner proof now covers floor((a+b+2ab)/3) sign triples. The removed phase rails contributed 2ab(c−1)/3, an integer. Adding and lifting each sign triple together with its negative proves the formula. There is no large-modulus corner search in the signed calculation.

## Literal replay

The code checks the signed relations for 71ᵃ239ᵇ through a,b≤8. It uses exact CRT-coordinate sums, checks the additive heights, and recovers signs and the phase difference modulo seven using just the two base log tables. Hence there is no enumeration of the large residue ring.
```js
function bank(a,b){
 const A=(a-1)%3+1,B=(b-1)%3+1,T=[];
 const donor=(i,j,u,v,s=0)=>T.push([i,j,u,v,s]);
 if(A===1){for(let j=1;j<=B;j++)donor(1,j,0,j);}
 else if(B===1){for(let i=1;i<=A;i++)donor(i,1,i,0);}
 else if(A===2&&B===2){
  donor(1,1,1,0);donor(1,2,0,2);donor(2,1,0,1);donor(2,2,2,0);
 }else if(A===2&&B===3){
  donor(1,1,1,0);donor(2,1,0,1);donor(1,2,0,2);donor(2,2,2,0);donor(1,3,0,3);
 }else if(A===3&&B===2){
  donor(1,1,0,1);donor(1,2,1,0);donor(2,1,2,0);donor(2,2,0,2);donor(3,1,3,0);
 }else{
  donor(2,1,1,1,0);donor(1,2,1,1,1);
  donor(1,3,1,0);donor(3,1,0,1);donor(2,2,2,0);
  donor(2,3,0,3);donor(3,2,0,2);donor(3,3,3,0);
 }
 for(let k=A+1;k<=a;k+=3){
  for(let i=k;i<k+3;i++)donor(i,1,i,0);
  for(let j=2;j<=B;j++){donor(k+1,j,k,j,0);donor(k+2,j,k,j,1);}
 }
 for(let k=B+1;k<=b;k+=3){
  for(let j=k;j<k+3;j++)donor(1,j,0,j);
  for(let i=2;i<=a;i++){donor(i,k+1,i,k,0);donor(i,k+2,i,k,1);}
 }
 return T;
}
const mod=(a,p)=>(a%p+p)%p;
function logs(p){const d=new Map();for(let a=1,j=0;!d.has(a);j++,a=a*2%p){d.set(a,[0,j]);d.set(p-a,[1,j]);}return d;}
const L=[logs(71),logs(239)];
for(let a=1;a<=8;a++)for(let b=1;b<=8;b++){
 const P=71n**BigInt(a),Q=239n**BigInt(b),pp=i=>71n**BigInt(a-i),qq=j=>239n**BigInt(b-j);
 const read=(x,o,m,F,t)=>{x=mod(x,m);if(!x)return [0,0,0];while(x%o===0n){x/=o;t--;}return [t,...F.get(Number(x%o))];};
 const used=new Set;
 function add(A,B,C){
   if(mod(A[0]+B[0]-C[0],P)||mod(A[1]+B[1]-C[1],Q))throw Error("sum");
   for(const [u,v] of [A,B,C]){
    const [i,s,x]=read(u,71n,P,L[0],a),[j,t,y]=read(v,239n,Q,L[1],b);
    const h=[i,j,i&&j?s^t:0,i&&j?((y-x)%7+7)%7:0].join(",");
    if(!i&&!j||used.has(h))throw Error("repeated "+[a,b,h,u,v]);used.add(h);
   }
 }
 const half=(x,m)=>mod(x*((m+1n)/2n),m);
 for(let i=1;i<=a;i++)for(let j=1;j<=b;j++)for(const h of [2,5])for(const s of [1n,-1n]){
  const u=pp(i),v=s*(2n**BigInt(h))*qq(j);
  add([u,v],[u,-2n*v],[2n*u,-v]);
 }
 for(const [i,j,u,v,s] of bank(a,b)){
  const t=BigInt(s?-1:1);
  if(i===u){
    const C=[pp(u),v?t*qq(v):0n],x=half(C[0],P),y=qq(j)*2n**6n;
    add([x,y],[x,C[1]-y],C);
  }else{
    const C=[u?pp(u):0n,t*qq(v)],y=half(C[1],Q),x=pp(i)*2n**6n;
    add([x,y],[C[0]-x,y],C);
  }
 }
 if(used.size!==3*Math.floor((a+b+14*a*b)/3))throw Error("packing");
}

```
