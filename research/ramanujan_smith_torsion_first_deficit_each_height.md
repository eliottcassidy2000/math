# Exact first deficit at every torsion height, and the first triple-sum layer

In the [primitive torsion quotient](https://github.com/eliottcassidy2000/math/blob/8ba2f9e8c9c643feee908a01876cd827691fed03/research/marked-smith-torsion-deficit-first-sumset-layers.md), use N×C_d with identity only at height zero. Count missing **positive** sites, i.e. excess deficit above the forced height-zero loss. For a specified hole (h,z) with h≥2, let f(z)=#{x in C_d:2x=z}. The least possible count, when there are no required generator marks at heights ≤h, is exactly
```
h=2k+1:  kd+1,
h=2k:    (k−1)d+(d+f(z))/2+1.
```
These are lower bounds even with generator marks. Thus odd heights have a uniform first deficit; at even heights the distinction is whether the marked torsion coordinate can be doubled.

For every pair of distinct complementary heights summing to h, the no-sum condition pairs all d coordinates at one level bijectively with the other. Each pair needs a hole; different level pairs are disjoint. For h even the middle level pairs with itself via x↦z−x, requiring one deletion per orbit including each fixed point. Add the hole (h,z). For equality, delete all sites below the middle, retain all above the middle except (h,z), and on an even middle retain one element per two-element orbit and no fixed points. The only sum of two retained positive heights that could hit a deleted site is the middle-plus-middle sum, which the orbit test excludes. This gives the sharp construction for every h and every z.

## Exact dictionary when height three first appears

At excess d+1, a height-three hole is possible, but height four or higher is not (for d≥2). Indeed the bound for h=4 is d+(d+f(z))/2+1>d+1, and it increases for higher h. Let z be the unique missing coordinate at height three. For a retained height-one set S, the retained height-two set must be exactly C_d \ (z−S): every one of the d complementary pairs deletes exactly one entry. The only remaining closure test is
```
z ∉ S+S+S.
```
This is equivalent to requiring S+S to be contained in the retained height-two set. Required generator marks can be kept at these heights exactly when F_1⊂S, F_2 avoids z−S, and z∉F_3. Every other positive level is full. Hence this is an exact classification and enumerator, not just a construction.

For prime p>3 away from generator marks at heights 1,2,3, translate by z/3. The number of such first height-three monoids is then p times the number of subsets of F_p with no three terms summing to zero, where repetitions are allowed. For p=5,7,11,13,17 these counts are **35,112,1001,2704,17493**. At p=7, for instance, there is one empty set, six singletons and nine two-point sets per prescribed sum. This is distinct from the [height-two count of 112 at another deficit](https://github.com/eliottcassidy2000/math/blob/8ba2f9e8c9c643feee908a01876cd827691fed03/research/marked-smith-torsion-deficit-first-sumset-layers.md).

```js
const want=[35,112,1001,2704,17493];
for(const [i,p] of [5,7,11,13,17].entries()){
 let count=0;
 for(let mask=0;mask<1<<p;mask++){
  const S=Array.from({length:p},(_,x)=>x).filter(x=>mask>>x&1);
  if(!S.some(x=>S.some(y=>mask>>((p-(x+y)%p)%p)&1)))count++;
 }
 if(p*count!==want[i])throw Error([p,count]);
}
```
These count primitive marked coordinate models at their first such deficit. They are not a projective Lean comparison.
