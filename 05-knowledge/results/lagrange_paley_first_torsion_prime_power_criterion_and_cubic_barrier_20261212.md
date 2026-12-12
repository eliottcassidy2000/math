# Prime-power Paley torsion collisions: the ordinary gate and a cubic barrier

[Fermat's first-prime criterion](https://github.com/eliottcassidy2000/math/commit/dda5ed05431a1cd8a53052f7ada55400a9bed5f5) extends to all odd prime powers, with one extra condition. Let q=p^f and B=2^r, r≥3. Two Paley K₄ branch cards with the same point count, both full at B/2 and only one full at B, exist exactly when

    q ≡ 1 (mod B), and for some positive multiple M of B²,
    (q+1−M)² ≤ 4q and p does not divide q+1−M.

Moreover, **if B≥256, no nonprime field q<B³ can meet the criterion**. Thus a first prime below B³ is automatically first among prime powers, a conclusion that does not require enumerating any composite field orders.

## Why exactly one condition is added

Full rational B-torsion implies B∣q−1 by the Weil pairing, and B²∣M. Let t=q+1−M, so t≡2 mod B. If p∣t, the finite-field trace list ([Waterhouse, Theorem 4.1](https://archive.numdam.org/item/10.24033/asens.1183.pdf#page=17)) leaves only scalar Frobenius. Indeed t=0 or odd t is impossible. In odd degree the remaining odd-characteristic nonzero supersingular option has p=3, in which case q≡3 mod 8. In even degree the only possible even nonzero supersingular traces are ±2√q, making Frobenius the scalar [±√q]. The scalar assertion also follows because the corresponding difference endomorphism has degree zero. Its rational groups do not vary with the curve, so it cannot witness a collision.

If p∤t then the class is ordinary and exists by the same trace theorem. [Voloch's group classification](https://www.numdam.org/item/10.24033/bsmf.2107.pdf#page=2) realizes C_(B/2)×C_(2M/B) and C_B×C_(M/B), since each smaller cyclic factor divides both the larger factor and q−1. Both have full rational 4-torsion. Fermat's pole construction uses only quadratic characters and works verbatim over F_q: there are (M−16)/8 eligible poles on a split monic cubic with square branch differences. It produces actual Paley K₄ quartets of the same trace without twisting.

## Why nonprime fields are absent below B³ at large B

If f≥3 is odd, raising to f is an automorphism of the unit group modulo B, a finite 2-group. Then q≡1 forces p≡1 mod B, and p^f≥(B+1)³.

If f is even, write q=a². Since a is odd and a²≡1 mod B, exactly one of a−1,a+1 has valuation one, so the other is divisible by B/2. Set z to that neighboring multiple of B/2. Hasse gives |√M−a|≤1; hence |√M−z|≤2 and both numbers are at most a+1. If M≠z² then

    0 < |M−z²| < 4(a+1).

Both M and z² are multiples of B²/4. Thus whenever a+1≤B²/16 they must be equal. That is a Hasse endpoint, with t=±2a, dismissed above. For B≥256 and q<B³, the integer a satisfies a+1≤B^(3/2)≤B²/16. This proves the cubic barrier. The argument also gives the separate square-field exclusion a+1≤B²/16 at any level.

## First nonprime field at B=8

The first genuinely nonprime field supporting the collision is F₁₂₁. The only nonprime eligible field orders in the 64-point Hasse interval are 49 and 81, both scalar endpoints; below 121 there are no others with q≡1 mod 8 and enough points to reach a second admissible multiple of 64. At 121 take M=128 and t=−6, ordinary. In F₁₁[η]/(η²−2), literal examples are

| Branch quartet | Group |
|---|---|
| {0,1,5,10} | C₈ × C₁₆ |
| {0,2,8,6η} | C₄ × C₃₂ |

Both curves have 128 points and full rational 4-torsion; point counts and literal doubling separate the next layer. The code packs a+bη as a+11b.

```js
const p=11,q=p*p,m=x=>(x%p+p)%p, F=Array.from({length:q},(_,i)=>i);
const pack=(a,b)=>m(a)+p*m(b);
const add=(x,y)=>pack(x%p+y%p,Math.floor(x/p)+Math.floor(y/p));
const neg=x=>pack(-(x%p),-Math.floor(x/p)),sub=(x,y)=>add(x,neg(y));
function mul(x,y){
 const a=x%p,b=Math.floor(x/p),c=y%p,d=Math.floor(y/p);
 return pack(a*c+2*b*d,a*d+b*c);
}
const inv=new Int16Array(q),root=new Int16Array(q).fill(-1);
for(const x of F){
 root[mul(x,x)]=x;
 if(x)inv[x]=F.find(y=>mul(x,y)===1);
}
const ch=x=>x===0?0:root[x]<0?-1:1;
const found=new Map();
for(const l of F.slice(2)){
 if(ch(l)!==1||ch(sub(l,1))!==1)continue;
 const f=x=>mul(x,mul(sub(x,1),sub(x,l))),N=q+1+F.reduce((z,x)=>z+ch(f(x)),0);
 if(N!==128)continue;
 const H=[],A=neg(add(1,l));
 const dbl=v=>{
  if(!v||!v[1])return null;
  const [x,y]=v,s=mul(add(add(mul(3,mul(x,x)),mul(2,mul(A,x))),l),inv[mul(2,y)]);
  const z=sub(sub(mul(s,s),A),mul(2,x));
  return [z,sub(mul(s,sub(x,z)),y)];
 };
 let V=F.flatMap(x=>root[f(x)]<0?[]:root[f(x)]===0?[[x,0]]:[[x,root[f(x)]],[x,neg(root[f(x)])]]);
 for(let j=1;j<=5;j++){V=V.map(dbl);H.push(1+V.filter(x=>!x).length);}
 if(H[1]!==16||found.has(H[2]))continue;
 const h=F.find(t=>[0,1,l].every(e=>ch(sub(e,t))===1));
 const Q=[0,...[0,1,l].map(e=>inv[sub(e,h)])];
 if(Q.some((a,i)=>Q.slice(i+1).some(b=>ch(sub(a,b))!==1)))throw Error('not a clique');
 const P=q+2+F.reduce((z,x)=>z+ch(Q.reduce((a,e)=>mul(a,sub(x,e)),1)),0);
 if(P!==N)throw Error('quartic');
 found.set(H[2],{l,h,Q,H,N});
}
if(!found.has(32)||!found.has(64))throw Error('witness');
console.log([...found]);
```
