# Exact permanent collars on every prime wheel p≥7

The [finite collar audit through 47](https://github.com/eliottcassidy2000/math/blob/6e898904cadce0518178e331deb8b494aa55ed46/research/gilbreath-clean-wheel-collars-primes-through-47.md) stabilizes for a simple symbolic reason. Let (c,g,y) denote phase, gap, and label, with the next state at phase c+1 obtained by
```
g' = g ± (c+1),     y' = y+g'.
```
A state is clean when y≠0. The minimal forward and backward permanent collar lengths, respectively, are **(3,4) at every prime p≥11 other than 13**, **(4,5) at 13**, and **(2,2) at 7**. Here a collar tests existence of a clean extension of that many steps. This is a classification of each end separately, not a uniform length to join arbitrary surviving ends.

## All permanently excluded clean entrance states

The entry at phase c is excluded if it has one of the following gap/label pairs, written mod p. At entries with ±, take the signs together.
```
phase −1:  g+y=0
phase −2:  (g,y)=±(3,−4)
phase −3:  (g,y)=±(5,−7), unless p=7
phase −4:  (g,y)=±(2,1), only at p=13
```
All other clean states admit an indefinitely long clean forward route.

In the first pruning round both child labels could vanish only if their difference 2(c+1) is zero, yielding phase −1 and g+y=0. In each later round a new exclusion can occur only one phase earlier than the exclusions newly made in the prior round. At phase −2 two different children cannot both hit the line g'+y'=0, since their values on that line differ by 4(c+1)≠0. One child on the line and the other with zero label gives exactly ±(3,−4) by solving the two linear equations.

For phase −3 the just-excluded child labels at the next phase are ±4. The two child labels differ by ±4, so they cannot both hit the pair ±4 (their difference there would be ±8). The one-zero case gives ±(5,−7). At p=7 its label is already zero, so there are no new exclusions. For phase −4 the same test compares a two-child label difference ±6 with the exclusion pair ±7. Both children cannot hit the pair (that difference would be ±14), while one zero is possible exactly when 7≡±6, i.e. p=13. Solving for the older gap and label there gives ±(2,1). At phase −5 on 13 neither a single hit plus zero nor two hits can occur: ±8 is neither ±1 nor ±2. Once any round adds nothing the pruning is at a fixed point, proving that no later phases supply new exclusions. The deepest newly excluded states show that the stated forward depths are minimal.

## Backward collar from the same table

In one reverse step the next earlier label is y−g, independent of the sign choice. Use the transformed coordinates
```
(c̃,g̃,ỹ) = (−c−1, −g, y−g).
```
The reverse transition becomes precisely the forward transition in these coordinates. A clean reverse path of k≥1 steps exists iff y≠0 and the transformed state has a clean forward path of k−1 steps: the shifted label coordinate counts the earlier original labels, and the final reverse sign need not be fixed. In particular both collars can be checked from one list.

A last-round forward exclusion yields a last-round reverse exclusion one step later only if the inverse-transformed original label ỹ−g̃ was nonzero. At p≥11 other than 13 it is ±12 up to sign; at 13 it is ±1. At 7 the deepest phase −2 exclusions have ỹ−g̃=±7=0, so these are not new reverse exclusions; phase −1 line states still give depth two. This proves minimality and sufficiency of the backward sizes.

The result concerns a single prime modulus at a time. It does not assert that viable endpoints glue after the same length at every prime, that independently viable paths are the same sign word under CRT, or that a clean wheel path visits actual primes.

## Independent replay through 61

```js
function collars(p){
 const mod=x=>(x%p+p)%p,N=p*p*p, decode=i=>[Math.floor(i/(p*p)),Math.floor(i/p)%p,i%p], key=(c,g,y)=>mod(c)*p*p+mod(g)*p+mod(y), clean=Array.from({length:N},(_,i)=>i%p!==0);
 const f=(i,s)=>{const [c,g,y]=decode(i),h=g+s*(c+1);return key(c+1,h,y+h)};
 const b=(i,s)=>{const [c,g,y]=decode(i);return key(c-1,g+s*c,y-g)};
 function close(step){let a=clean,round=0;for(;;){const z=a.map((ok,i)=>ok&&(a[step(i,1)]||a[step(i,-1)]));if(z.every((x,i)=>x===a[i]))return [a,round];round++;a=z}}
 const [F,fj]=close(f),[B,bj]=close(b);
 function forward(c,g,y){
  if(!y)return false;
  if(c===p-1&&mod(y+g)===0)return false;
  const tab=[[-2,3,-4],...(p===7?[]:[[-3,5,-7]]),...(p===13?[[-4,2,1]]:[])];
  return !tab.some(([t,h,a])=>c===mod(t)&&[1,-1].some(s=>g===mod(s*h)&&y===mod(s*a)));
 }
 for(let i=0;i<N;i++){const [c,g,y]=decode(i);
 if(F[i]!==forward(c,g,y)||B[i]!==Boolean(y&&forward(mod(-c-1),mod(-g),mod(y-g))))throw Error("classification");}
 return [p,fj,bj,F.filter(Boolean).length,B.filter(Boolean).length];
}
const out=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61].map(collars);

if(String(out[0])!=="7,2,2,286,246"||String(out[2])!=="13,4,5,2010,1854"||
   String(out.at(-1))!=="61,3,4,223196,219536")throw Error("fixture");
```
