# First-odd Gilbreath aliases before and after the direction bit

Use the half-gaps of consecutive odd primes and iterate adjacent absolute differences. Depth zero is the original half-gap row. Keep the left address fixed and ask for its **first odd depth**, not a later odd value. The [marked borrow bit](https://github.com/eliottcassidy2000/math/blob/ee7346efeed5213b3f9265648778ef4322234a19/research/gilbreath-dyadic-height-one-bit-prime-wheel-alias.md) resolves 1 from 3, and [Littlewood's odd-boundary simplification](https://github.com/eliottcassidy2000/math/blob/a88434c218042710b7f436bcf55caaf9a5beb92a/research/littlewood-gilbreath-dyadic-first-odd-apex-signed-bit.md) gives it by the product of the comparisons on the single odd path. Here are actual consecutive-prime aliases with first odd depth four, including **1 versus 5 after the entire odd-path direction record is given**. They are interior cones, not the wall at 2.

| comparison | first prime | five half-gaps | apex |
|---|---:|---|---:|
| before direction mark | 29,390,707 | (8,10,38,12,9) | 3 |
| before direction mark | 40,037,497 | (8,42,6,12,9) | 1 |
| after direction mark | 5,563,387 | (2,4,42,2,7) | 1 |
| after direction mark | 7,186,033 | (2,28,18,2,7) | 5 |

Each pair has the same two exact end gaps and the same total span. The first pair agrees coordinatewise mod 32. The second pair agrees coordinatewise mod 24 and has the **same** direction word (+,−,+,−) along its odd path, including the final comparison. The unions of the two pairs' centered offset sets are separately prime-admissible: at p=2,3,5,7 they leave respectively (1,1,1,3) and (1,1,1,3) allowed starts (the replay computes the exact counts). Both endpoint sets have fewer than 11 offsets, so larger primes cannot cover the whole field. This joint admissibility gives a common allowed start residue for each finite wheel; it does not assert that two different consecutive-prime blocks share a starting prime.

## Arbitrary finite residue precision

Let W be any positive multiple of 420, and additionally a multiple of any chosen input modulus M. Then the following two alternative half-gap pairs have exactly the stated apices:

```
1 versus 3:
 G1=(6,W+8,4,W+12,9)     G2=(6,8,4,2W+12,9)
 apices 1, 3, respectively.

1 versus 5 with the direction word fixed:
 G3=(2,10,8,W+6,3)       G4=(2,W+10,8,6,3)
 apices 1, 5, respectively.
```

In either pair the full input residue word, exact end gaps, and span agree. In the first pair **one** strict sign in the whole comparison triangle differs, on the odd path. In the second pair both odd paths have the same directions (−,+,−,+); only two off-path signs differ. You can see the second pair's depth-three rows directly: G3 gives (W−10,W−9), and G4 gives (W−6,W−1). All earlier named left apices have even parity: the first four half-gaps are even, and the fifth is odd, so the right boundary of the cone is its unique odd path. The pair's prime-offset union has at most eight elements, and modulo each of 2,3,5,7 it reduces to the original offset pattern at W=0, which is admissible. Thus no finite prime wheel or fixed input precision can eliminate this same-direction 1/5 alternative. The actual example above is unconditional; the ordinary use of prime-tuples conjectures to realize the whole parametric family is only conditional.

Depth four is the least dyadic depth at which this is possible **with both exact end half-gaps and total span fixed**: two end gaps determine a depth-one word, and at depth two the span then fixes the middle gap.

## Why the mark works for 1 versus 3, not for 1 versus 5

The mod-2 Pascal rule at one address implies the first odd depth d occurs exactly when the first d inputs there are even and the next is odd (the coefficient of the newest input is 1). Unroll signed differences modulo 4. Every even input contributes its unsigned path count times that input, because signs are immaterial on even residues. At dyadic depth all interior path counts are even, so those terms vanish. The odd endpoint has just one path, and its contribution is its residue times the product of the directions. In our half-gap normalization the apex residue is therefore g_0 + epsilon*g_d mod 4. This is a statement at a marked address; it cannot tell 1 from 5.

## Replay

```js
function calc(g){
 let x=g.slice(),left=[x[0]],spine=[],all=[];
 while(x.length>1){
  const d=x.slice(1).map((v,i)=>v-x[i]),s=d.map(Math.sign);
  if(s.includes(0))throw Error('tie');
  spine.push(s.at(-1));all.push(...s);x=d.map(Math.abs);left.push(x[0]);
 }
 if(left.slice(0,-1).some(v=>v%2)||!(left.at(-1)%2))throw Error('not first odd');
 return {a:left.at(-1),spine,all};
}
const off=g=>g.reduce((a,h)=>[...a,a.at(-1)+2*h],[0]);
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
function primePacket(p,g){const o=off(g),a=[];for(let t=0;t<=o.at(-1);t++)if(prime(p+t))a.push(t);
 if(a.join()!==o.join())throw Error('not consecutive');}
function pair(g,h,m,wants,sameSpine){
 if(g[0]!==h[0]||g[4]!==h[4]||off(g).at(-1)!==off(h).at(-1)||g.some((a,i)=>(a-h[i])%m))throw Error('marks');
 const a=calc(g),b=calc(h);
 if([a.a,b.a].join()!==wants||(a.spine.join()===b.spine.join())!==sameSpine)throw Error('apices');
 const U=[...new Set([...off(g),...off(h)])];
 const good=[2,3,5,7].map(p=>p-new Set(U.map(x=>x%p)).size);
 if(U.length>8||good.some(x=>!x))throw Error('wheel');
 return good;
}
const a=[8,10,38,12,9],b=[8,42,6,12,9],c=[2,4,42,2,7],d=[2,28,18,2,7];
for(const [p,g] of [[29390707,a],[40037497,b],[5563387,c],[7186033,d]])primePacket(p,g);
const counts=[pair(a,b,32,'3,1',false),pair(c,d,24,'1,5',true)];
for(const W of [420,840,1260,420*4096]){
 pair([6,W+8,4,W+12,9],[6,8,4,2*W+12,9],W,'1,3',false);
 pair([2,10,8,W+6,3],[2,W+10,8,6,3],W,'1,5',true);
}
console.log(counts);
```
