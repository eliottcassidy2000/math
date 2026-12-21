# The fifth ternary wreath rung has order 221184 and center C₂⁴

Starting with [the fourth rung](https://github.com/eliottcassidy2000/math/blob/c4143ed5f3e254b70a5c9b3797147831f7790906/research/gauss-ternary-wreath-fourth-ordinary-aut-rung.md), write G₄=Q⋊K, with K=P⋊S the same complete order-432 quotient. The 2-group Q is D₈×C₂. The new ordinary rung has order 432·512=221184, and its center is elementary abelian of order 16.

## The sixteen-element register and its outer action

Let V=F₂², J its shear, and L=1+J. A fourth-rung cocycle is described by (u,v) with Lu=Lv. Choose a basis of V with fixed line first; write (u,v)=((s,c),(t,c)). The linear coefficient involution j acts by (s,t,c)↦(s+c,t+c,c). Therefore in Q there are generators x=(0,0,1), w=(1,0,0), and j. The element [x,j] is the fixed vector z=(1,1,0); w and z are independent central involutions. These are the relations D₈×C₂.

For k∈K, conjugation on a cocycle is d'(g)=d(g)+(1−τ(g))d(k), where τ sends the order-eight generator a of S to J and its involution b to 1. So on Q both a and b act by the same automorphism R: x↦wx, w↦w, j↦j. This is different from the previous rung, where only a acted. P acts trivially.

## Why the finite check is exhaustive

The unique Sylow 3-subgroup is P, and C_{G₄}(P)=Q×Z(P), so Q is characteristic. Aut G₄→Aut K splits via conjugation by K because K is complete. An automorphism in the kernel restricts to f∈Aut Q and sends a to u a, b to v b, with u,v∈Q. It fixes P elementwise: for g∈P its image xg has order dividing three and x commutes with g, while x has 2-power order. The two conditions on (f,u,v) are:

- the images (u,a),(v,b) obey the three defining relations of S: a⁸=b²=1 and bab⁻¹=a³;
- fR=Inn(u)Rf=Inn(v)Rf, the two mixed conjugation relations with Q.

These suffice by the semidirect-product presentation; the inverse exists by bijectivity on kernel and quotient. The first restriction gives 96 ordered pairs (u,v). Q has 64 automorphisms. There are 512 compatible triples, i.e. the exact full kernel, not an order estimate.

For the center, the complete quotient is centerless, so check exactly the kernel elements that commute with every kernel element and with the lifts a,b. The lift P acts trivially here. The check gives 16 elements, each squaring to identity. Thus the binary center doubles in dimension while the nonbinary quotient is unchanged. This is an exact finite rung, not a claim of indefinitely repeating doubling.

## Replay

Bit coordinates in Q are x, w, w+z, j. Thus z is 6, and the product adds z exactly when the left j and right x coordinates are set. The conjugation test for a or b with selected image d uses f↦RfR and updates an image q by d⁻¹qR(d).

```js

const W=16,r=[1,2,4,8],L=Array.from({length:W},(_,i)=>i);
const M=(a,b)=>a^b^((a&8)&&(b&1)?6:0); // bits: x=(1), w=(2), w+z=(4), h=(8)
const R=a=>a^((a&1)?2:0);
const I=a=>M(a,M(a,a));
const inn=(q,x)=>M(M(q,x),I(q));
const Z=L.filter(x=>L.every(y=>M(x,y)===M(y,x)));
const autom=[];
for(const x of L)for(const h of L)for(const w of Z){
 const z=M(M(x,h),M(I(x),I(h)));
 const ww2=M(w,z);
 let vals=L.map(a=>[x,w,ww2,h].reduce((v,g,i)=>a&(1<<i)?M(v,g):v,0));
 if(new Set(vals).size===16&&L.every(a=>L.every(b=>vals[M(a,b)]===M(vals[a],vals[b]))))autom.push(vals);
}
function E(a,b){return [M(a[0],a[1]?R(b[0]):b[0]),a[1]^b[1]];}
const Z0=[0,0],eq=(u,v)=>u[0]===v[0]&&u[1]===v[1];
function PE(a,n){let b=Z0;for(let i=0;i<n;i++)b=E(b,a);return b;}
const cross=[];
for(const x of L)for(const y of L){
 const a=[x,1], b=[y,1];
 if(eq(PE(a,8),Z0)&&eq(PE(b,2),Z0)&&eq(E(E(b,a),b),PE(a,3)))cross.push([x,y]);
}
const compat=(f,x)=>L.every(y=>f[R(y)]===inn(x,R(f[y])));
const kernel=[];
for(const [x,y] of cross)for(let i=0;i<autom.length;i++){let f=autom[i];if(compat(f,x)&&compat(f,y))kernel.push([i,x,y]);}
const AI=new Map(autom.map((a,i)=>[a.join(),i]));
const compose=(F,G)=>{
const [i,u,v]=F,[j,x,y]=G, A=autom[i],B=autom[j],k=AI.get(B.map(w=>A[w]).join());
return [k,M(A[x],u),M(A[y],v)];};
const KK=new Set(kernel.map(q=>q.join()));
if(kernel.some(a=>kernel.some(b=>!KK.has(compose(a,b).join()))))throw Error("not group");
const Act=(F,j)=>{let [i,x,y]=F,d=j===0?x:y,A=autom[i];return [AI.get(L.map(w=>R(A[R(w)])).join()),M(M(I(d),x),R(d)),M(M(I(d),y),R(d))];};
const central=kernel.filter(F=>kernel.every(K=>compose(F,K).join()===compose(K,F).join())&&[0,1].every(j=>Act(F,j).join()===F.join()));
if(autom.length!==64||cross.length!==96||kernel.length!==512||central.length!==16||central.some(x=>compose(x,x).join()!=="0,0,0"))throw Error("census");
console.log("Aut order =",432*kernel.length,"center = C2^4");

```
