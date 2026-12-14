# A paired seam forbids a third straight clock doubling

The [general stroboscopic clock theorem](https://github.com/eliottcassidy2000/math/commit/053a7a1c3a75839431a331989a877b75308729b8) allows doubling at each seam. For a constant nonnegative integral driver the first three seams cannot all double. **Their eventual period divides 4**, not 8, for arbitrary nonnegative integer seeds and transient. At distance d≥3 this improves the general constant-driver bound to 2^(d−1); the improved bound is sharp at d=3,4,5,6. No binary assumption is needed.

**Paired seam lemma.** Let a periodic driver be written in adjacent pairs (c,c−a), with a fixed a≥0 and c≥a allowed to vary from pair to pair. The paired response is
`G_c(x) = ||x−c|−(c−a)|`.
On [0,a] this is a−x, independently of c. For x≥a, G_c(x)≤x−a: below c it is exactly x−a, and above c use |x−(2c−a)|≤x−a. For a>0 an integral bounded input therefore enters [0,a] in finitely many pairs and then every pair acts as the same reflection. A driver period made of an even number of these pairs cannot double; one made of an odd number can do so only through that reflection. For a=0 the paired sequence is nonincreasing and eventually constant, so no doubling regardless of the number of pairs. These assertions refer to the period of the complete time trace, including between-pair samples, with the driver phase retained.

**Application.** Rotate the first response to a constant driver to the period-two word (a,b) with 0≤a≤b, unless it is already constant. The response sampled every two steps evolves by F(x)=||x−a|−b|. For a<b every nontrivial two-cycle of F consists of z and a+b−z with a≤z≤b. To see this, on [0,a] the formula is x+b−a, on [a,a+b] it is a+b−x, and above that it is x−a−b. For x<a the second iterate is either x+2(b−a) or 2a−x, both strictly larger than x. For a+b<x, repeated translations enter [0,a+b], which is invariant. A point in (b,a+b] maps below a, so cannot belong to a two-cycle. This includes a=0. In the exceptional case a=b the driver is constant and the extra doubling did not happen.

Hence if the second seam really doubles, the **literal four-sample word**, in its correct phase, is (z,z−a,a+b−z,b−z). It has two adjacent pairs with common decrement a. The paired seam lemma prevents 4→8 next. If an earlier seam already did not double, the general doubling theorem gives the same period bound. The examples below show that later increases still happen; treating the obstruction as a permanent period-four cap would be false. The [binary-guard atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-periodic-tail-binary-boundary-guard.md) suggested keeping the phase and full pair data instead of only the period.

This is a statement about forced periodic continuations, not about any actual prime tail.

```js
function least(s){for(let d=1;d<=s.length;d++)if(s.length%d===0&&s.every((x,i)=>x===s[i%d]))return s.slice(0,d);}
function column(s,x){
 const L=s.length, seen=new Map(), a=[];
 for(let t=0;;t++){const key=L*x+t%L;if(seen.has(key))return least(a.slice(seen.get(key)));
 seen.set(key,t);a.push(x);x=Math.abs(x-s[t%L]);}
}
const check=[
 [1,[0],2],[1,[0,0],4],[1,[0,0,0],4],
 [1,[0,0,0,0],8],[8,[0,0,7,2,0],16],[11,[0,0,9,2,0,0],32]
];
for(const [driver,seeds,t] of check){
 const y=seeds.reduce((s,x)=>column(s,x),[driver]);
 if(y.length!==t)throw Error("wrong period "+y.length);
}
console.log(check);
```

The same seeds work when all columns are initialized **simultaneously**, not just at successive periodic resets. Direct check:
```js
for(const [driver,seeds,t] of check){
 let a=[driver,...seeds],n=0;const seen=new Map(),out=[];
 while(!seen.has(a.join())){
  seen.set(a.join(),n++);out.push(a.at(-1));
  a=a.map((x,i)=>i?Math.abs(x-a[i-1]):x);
 }
 if(least(out.slice(seen.get(a.join()))).length!==t)throw Error("simultaneous");
}
```
