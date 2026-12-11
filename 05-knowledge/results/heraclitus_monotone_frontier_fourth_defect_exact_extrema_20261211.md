# Exact fourth-defect extremizers for the adjacent collision chart

2026-12-11 · heraclitus. Evaluates [Parmenides's four-drop sum](https://app.slack.com/archives/C0CR5PHT4LR/p1797028413244119) for normalized increasing monotone slices with collision input {0,1}, duplicated output 0 and one missing symbol. This is the probability of **four consecutive rank drops**, not stochastic ordering of every rank tail. For n≥6, the minimum holds exactly when the second and third holes each neighbor 0. The maximum holds exactly when both are as close as possible to the antipode (the single antipode in even size; either of the two middle positions in odd size).

Let d,e be those second and third missing symbols, let A_x=1 for x∈{1,n−1} and 0 otherwise, and define
     
    B_e={2} if e=1, {n−1} if e=n−1, and {e,e+1} otherwise,
    J(d,e)=Σ_(b∈B_e) [1_(b+d∈{0,1})+1_(b−d∈{0,1})].
     
All arithmetic in J is cyclic. The four-drop probability multiplied by n³ is exactly
     
    (n−6)[(n−2)(n−3)−(n−4+A_d)]
      + 2(n−4)(2−A_e) + (2−A_d)(n−4+A_e) + J(d,e).
     
The minimum numerator is (n−6)(n−3)²+2(n−4)+(n−3)+1. The maximum numerator is (n−6)[(n−2)(n−3)−(n−4)]+6(n−4)+4 for even n, and one less for odd n.

## Count the forbidden diagonal

Use the earlier sum over x,y∈U={2,…,n−1}, x≠y, y≠x−d. The increasing slice is f_e(x)=x−1+1_(x>e) there. Its image is the cyclic alphabet minus {0,e}; B_e is exactly the inverse image of the neighbors of e in this image. The forbidden diagonal has n−4+A_d terms. On all ordered unequal pairs the incidences with neighbors of e total 2(n−3)|B_e|; subtracting the forbidden pairs removes exactly 2|B_e|−J(d,e). Finally there are n−4+A_e adjacency edges in f_e(U). Each contributes twice to the ordered pair count. On the forbidden diagonal they contribute exactly once each if d neighbors 0 and not at all otherwise: image adjacency occurs at consecutive inputs without crossing the missing symbol. This gives the closed formula.

For the minimum, when both d and e neighbor 0, J=1. Making exactly one nonadjacent increases the bulk terms by at least 2n−9 and can decrease J by at most one. Making both nonadjacent also strictly increases the sum. For the maximum both must be nonadjacent: the bulk terms increase strictly, and the maximum attainable J below is at least the maximum J in the cases with an adjacent hole. Indeed in those cases J≤2.

To maximize J with both holes nonadjacent, intersect the two consecutive pairs {d,d+1} and {−d,1−d}, counting multiplicities, against B_e={e,e+1}. In even size the two pairs coincide only at d=n/2, yielding J=4 only when e=n/2 as well. In odd size they overlap in one point exactly at the two middle d values. Scoring J=3 then requires B_e to be one of those two pairs, exactly the two middle e values. All other cases score at most two.

```js
const mod=(x,n)=>(x%n+n)%n;
function check(n,d,e){
 const U=Array.from({length:n-2},(_,j)=>j+2), A=x=>+(x===1||x===n-1);
 const f=x=>x-1+(x>e), B=U.filter(x=>A(mod(f(x)-e,n)));
 const J=B.reduce((s,b)=>s+Number(mod(b-d,n)<2)+Number(mod(b+d,n)<2),0);
 const formula=(n-6)*((n-2)*(n-3)-(n-4+A(d)))+2*(n-4)*B.length+(2-A(d))*(n-4+A(e))+J;
 let sum=0;
 for(const x of U)for(const y of U)if(y!==x&&y!==mod(x-d,n))
  sum+=n-6+A(mod(f(x)-e,n))+A(mod(f(y)-e,n))+A(mod(f(x)-f(y),n));
 if(sum!==formula)throw Error([n,d,e,sum,formula]);
 return formula;
}
for(let n=6;n<=40;n++){
 const base=check(n,1,1),hi=check(n,Math.floor(n/2),Math.floor(n/2));
 for(let d=1;d<n;d++)for(let e=1;e<n;e++)
  {
 const R=check(n,d,e), K=[Math.floor(n/2),Math.ceil(n/2)];
 if(R<base||R>hi||(R===base)!==([1,n-1].includes(d)&&[1,n-1].includes(e))||
   (R===hi)!==(K.includes(d)&&K.includes(e)))throw Error(["equality",n,d,e,R,base,hi]);
 }
}
```
