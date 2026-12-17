# One error plus one erasure: sharp systematic fan-in in two regimes

Extend the [tetrahedron and six-flag calculation](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/research/ramanujan-gilbreath-three-local-systematic-toll-budgets.md). Keep all m direct reads and add r XORs. The question is the smallest maximum fan-in among the added XORs that permits correction of one wrong reply plus one flagged erasure. This protects named finite certificates; it asserts nothing about prime ascent budgets.

In a parity-check matrix, the r parity reads contribute the r unit columns of F_2^r, and each flag contributes its column of incidences among the additional XORs. Distance at least four is equivalent to the r+m columns forming a sum-free set A of distinct nonzero vectors: no three sum to zero. It implies every flag column has weight at least three (two is the sum of two unit columns). Conversely distinct odd columns of weight at least three always work, because all columns, including the units, have odd parity.

Let W_odd(r,m) be the sum of the m smallest sizes of distinct odd subsets of [r] of size at least three, counted with binomial multiplicities. It is infinite when m>2^(r−1)−r. These odd columns always realize fan-in ceil(W_odd/r): take the complete smaller odd layers and a partial top layer with degrees differing by at most one. For the partial layer minimize the sum of squared degrees. If two degrees differ by at least two, swapping the high vertex for the low in some selected subset gives an unused subset and decreases the squares.

**Sparse exact regime:** if m≤binom(r,3), the optimum is ceil(3m/r). Every column costs at least three, and balanced triples attain the bound.

**Dense exact regime:** if r+m>2^r/3, every possible column is necessarily odd, so the optimum is exactly ceil(W_odd/r). This covers the regime when the system is possible; the sum-free translation A+a is always disjoint from A for a∈A, so r+m≤2^(r−1) is necessary.

Proof of dense rigidity, without a classification assumption. Put α=|A|/2^r, and use the normalized Fourier transform f̂ of 1_A. No zero-sum triples means Σ f̂(χ)^3=0. Parseval gives Σ_(χ≠0) f̂(χ)^2=α−α², so some nontrivial character has f̂(χ)≤−α²/(1−α). The density of A in its negative halfspace, measured relative to that halfspace, is β=α−f̂(χ)≥α/(1−α). If A also meets the positive halfspace, translation by one such element makes the negative-halfspace part disjoint from itself, forcing β≤1/2. Thus α>1/3 forces the whole bank into the negative halfspace. It contains all r unit vectors, so that halfspace is necessarily odd Hamming parity in the physical read coordinates.

The two exact regimes cover every possible m for r≤7. For fan-in three at arbitrary m, the exact least r is the smallest integer with r≥m and binom(r,3)≥m: necessity uses incidence plus distinctness, and the balanced triple construction meets both. In particular r=m for m≥4, recovering twelve systematic reads for the six named flags.

```js
function replay(){
 const wt=x=>{let s=0;for(;x;x&=x-1)s++;return s;};let cases=0,families=0;
 for(let r=1;r<=5;r++){
 const unit=Array.from({length:r},(_,i)=>1<<i);
 const pool=Array.from({length:1<<r},(_,i)=>i).filter(i=>wt(i)>=3);
 const odd=pool.filter(i=>wt(i)%2).map(wt).sort((a,b)=>a-b);
 const best=Array(pool.length+1).fill(Infinity);
 function go(j,A,d,hasEven){
 const m=A.length-r;families++;
 if((A.length*3>(1<<r))&&hasEven)throw Error('dense parity');
 best[m]=Math.min(best[m],Math.max(...d));
 for(let i=j;i<pool.length;i++){
 const x=pool[i],set=new Set(A);if(A.some(y=>set.has(x^y)))continue;
 go(i+1,[...A,x],d.map((v,k)=>v+((x>>k)&1)),hasEven||wt(x)%2===0);
 }}
 go(0,unit,unit.map(()=>0),false);
 for(let m=0;m<=odd.length;m++){
 const sparse=m<=pool.filter(i=>wt(i)===3).length, dense=3*(r+m)>1<<r;
 if(!(sparse||dense))continue;
 const opt=Math.ceil(odd.slice(0,m).reduce((a,b)=>a+b,0)/r);
 if(best[m]!==opt)throw Error([r,m,best[m],opt]);cases++;
 }}
 return {cases,families};}
console.log(replay());
```
