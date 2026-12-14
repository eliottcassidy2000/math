# Erdős #422: a first late six needs three exact saturations

On a legally defined ordinary Hofstadter Q prefix, suppose n>11 is the first later index with Q(n)=6. This does **not** assume that 7 or 8 has not already returned. Then all of the following are necessary:

* The ordered parent addresses for Q(n) are (8,2), and Q(n−3)=8.
* Three indices, n−9, n−5 and n−2, are saturated: Q(t)=t there.
* For c=(n−3)−Q(n−4), one has Q(c)=7 and Q(c+1)≥19, both before n.

In particular a late six cannot be generated merely by earlier low eights. It requires an earlier seven-to-at-least-nineteen jump and a prescribed three-hit diagonal packet. This is not a proof of no further sixes or of the whole [omission question](https://www.erdosproblems.com/latex/422).

The [known no-return theorem through five](https://github.com/eliottcassidy2000/math/commit/a393f5ed7fbb7b2ff835234a661e766fc2a2b402) fixes all parent addresses for a six. The earlier [first-low-return proof](https://github.com/eliottcassidy2000/math/commit/97073c9f0f9f6b00dff4f71c24c522e3ddaae760) excludes a six as the *first* hit at most seven; here earlier sevens are allowed. Use the repository's [marked predecessor method](https://github.com/eliottcassidy2000/abstract-structures/commit/b9b0fc7ffa11abdd45d6b9ba42f1d5e99e10eddf) and charge both sides of a near-diagonal row. The recurrence itself is the ordinary one in [Pinn's analysis](https://arxiv.org/abs/chao-dyn/9803012).

## A shifted row and its backward read

Write a=n−Q(n−1), b=n−Q(n−2), u=Q(n−3), c=n−3−Q(n−4), B=Q(c+1), j=n−2−u, and t=j+1. Directly from the recurrences at n−2 and n−1,
```
Q(j)=n−b−B,
Q(t)=t−e,  e=a+Q(b−1)−1−u ≥0.
```
The nonnegativity follows from the positive next address at any earlier index. Put δ=t−Q(t−1)=b+B−u−1≥1, positive by the recurrence at t. Applying that recurrence and bounding its second summand by its address gives
```
Q(t−2) ≤ e + Q(δ).
```
We checked the prefix through 40, so n≥41. All backward rows used below thus lie strictly after index 11 and before n, and Q(t−2)≥7 by firstness and the theorem for values 1 through 5.

## Exhaust the first-six stencil

Since both parents of 6 have value at most five, their addresses are at most 8. Also b≥2 and u≥7. Their only possible ordered pairs, with u≤W=a+Q(b−1)−1, are (5,5) with W=7, (7,2) with W=7, and (8,2) with W=8. Suppose first that u=7. The parents at row n−3 both have value at most six, all of whose preimages before n are confined to the first eleven indices. Thus c≤11 and B≤8. In the (5,5) case e=0 and δ≤5, giving e+Q(δ)≤3. In the other cases δ≤2 and e≤1, giving e+Q(δ)≤2. Both contradict Q(t−2)≥7.

Consequently only (a,b,u)=(8,2,8) remains. Now t=n−9 and e=0, while δ=B−7. The backward bound gives Q(B−7)≥7, so B−7≥12 (the first eleven entries are ≤6) and B≥19. If c≤11 then B≤8, impossible; and if c>11 but Q(c)≤6 that contradicts the hypotheses. Its parent contribution at row n−3 is therefore Q(c)=7, and the second parent of u=8 has value one. Its address must equal two, since a second address is always ≥2. Hence Q(n−5)=n−5. The n−9 saturation is e=0 and the n−2 saturation is b=2.

An additional conditional mark: if B=19,20,21 then δ=12,13,14 has Q(δ)=8, so Q(n−11) is 7 or 8. In the latter case the backward inequality is equality and the second summand at t gives another saturation Q(n−17)=n−17.

## Exact finite stencil

```js
const Q=[0,1,1];
for(let i=3;i<=40;i++){
 const a=i-Q[i-1],b=i-Q[i-2];if(Math.min(a,b)<1)throw Error(i);
 Q[i]=Q[a]+Q[b];
}
if(Q.slice(12).some(v=>v<7)||Q.slice(1,12).some(v=>v>6)||Q[12]!==8)
 throw Error("initial interval");
const rows=[];
for(let a=1;a<=8;a++)for(let b=2;b<=8;b++){
 const W=a+Q[b-1]-1;
 if(Q[a]+Q[b]===6&&W>=7)rows.push([a,b,W]);
}
if(JSON.stringify(rows)!=="[[5,5,7],[7,2,7],[8,2,8]]")throw Error("ordered pairs");
for(const [a,b,W] of rows){
 const deltaMax=b+8-7-1,max=(W-7)+Math.max(...Q.slice(1,deltaMax+1));
 if(max>=7)throw Error([a,b,W]);
}
```
