# Twelve is the least universal multiplier for six-sheet deck orientation

Let the columns be v(w)=(1,w) for w in the Boolean five-cube, with arbitrary nonnegative integer capacities. For every integral request in the integer span of its positive-capacity columns, if the bounded system is fractionally feasible then scaling the request and all capacities by 12 makes it integrally feasible. The [interior (4,5) semigroup example and the forced even and mod-three examples](https://github.com/eliottcassidy2000/math/blob/63a869828c16642c61f5cb800b032429972885e6/research/weil-deck-six-sheet-interior-scaling-semigroup-four-five.md) prove sharpness: a universal multiplier must be divisible by six, and six fails. This concerns the abstract deck orientation model, not extra geometric sheets.

## Only index five needs repair

At a vertex of the feasible box slice the columns corresponding to coordinates not at a bound are independent. Extend them to an invertible cube basis of six columns, allowing coordinates already at bounds and even zero capacities in the extension. The remaining coordinates are at integral bounds. The exact minor census below shows that every basis has determinant of absolute value 1,2,3,4, or 5. The first four cases clear at scale 12 by Cramer's rule.

For every determinant-five basis B and cube word w outside its integer lattice, the vector c=5 B^(-1)v(w) has each coordinate of absolute value 1,2,3, or 4. This is the second assertion checked below by replacement determinants. The lattice quotient has order five, so every nonzero residue generates it. Consequently, if the basis coordinates of our vertex are not already integral, then each has nonzero fractional part with denominator five. In particular all six coordinates are genuinely free and have positive capacity.

Let b' be the request after subtracting the contributions of the variables at their specified bounds outside the basis. Since the request belongs to the stock lattice and b' is not in the basis lattice, some positive-capacity word w outside the basis gives a nonzero quotient class. At scale 12 its current amount is at one bound. Move it inward by k copies, with 1≤k≤4 chosen so that the signed k copies of v(w) cancel the residue of 12b' in the order-five quotient. This inward move is within its scaled capacity. Adjust the basis amounts by the opposite signed vector kc/5. The congruence makes all six adjusted amounts integers.

## Why the adjustment cannot cross a capacity bound

In the direction of any one adjustment the original amount's distance to its corresponding bound is at least r/5 before scaling, where r is one of 1,2,3,4. Since the new amount is an integer and the bound is an integer, 12r ≡ k|c_i| mod 5. The adjustment fits if 12r≥k|c_i|. This is immediate whenever the product is at most 12; the only larger possibility is 16. In that case the congruence gives r=3, so the inequality again holds. This checks both lower and upper bounds by using the distance in the direction of the move.

## Standalone exact minor census

The determinant arithmetic below is fraction-free Bareiss on matrices with small integer entries. Replacing one augmented cube column is equivalent to a replacement determinant of the resulting 5×5 difference matrix. The script visits 906,192 six-subsets, including 320 determinant-five bases. Across outside-lattice replacement columns it checks 49,920 absolute coordinates; none is zero or ≥5.

```js
console.log((()=>{
function det(A,n){A=A.slice();let p=1,sg=1;for(let i=0;i<n-1;i++){if(!A[i*n+i]){let j=i+1;while(j<n&&!A[j*n+i])j++;if(j===n)return 0;for(let k=i;k<n;k++){let x=A[i*n+k];A[i*n+k]=A[j*n+k];A[j*n+k]=x;}sg=-sg;}let d=A[i*n+i];for(let j=i+1;j<n;j++){let f=A[j*n+i];for(let k=i+1;k<n;k++)A[j*n+k]=(A[j*n+k]*d-f*A[i*n+k])/p;A[j*n+i]=0;}p=d;}return sg*A[n*n-1];}
function D(W){let A=[];for(let j=1;j<6;j++)for(let i=0;i<5;i++)A.push(((W[j]>>>i)&1)-((W[0]>>>i)&1));return det(A,5);}
let hist={},bad=0,histC={},ex;const W=[];
function loop(start){if(W.length===6){let d=Math.abs(D(W));hist[d]=(hist[d]??0)+1;if(d!==5)return;for(let v=0;v<32;v++)if(!W.includes(v)){let c=W.map((_,i)=>Math.abs(D(W.map((w,j)=>i===j?v:w))));if(c.some(x=>x%5!==0)){for(const x of c)histC[x]=(histC[x]??0)+1;if(c.some(x=>x%5===0)){bad++;ex??=[W.slice(),v,c];}}}return;}for(let v=start;v<=32-(6-W.length);v++){W.push(v);loop(v+1);W.pop();}}
loop(0);if(bad||Object.keys(hist).some(d=>+d>5)||String(Object.values(hist))!=='350000,431232,107904,12864,3872,320')throw Error(JSON.stringify({hist,bad,ex}));return {hist,bad,histC};
})());
```
