# Exact minimum distance for the odd-prime oriented triangle register

Use the oriented triangle phase in [the prime-alphabet homometric construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e9ac204c3c6219b5dbfdb475f8210ec69a823d5b/sources/split-witt-prime-alphabet-homometric-triangle-register.md). For V=F_p^r, p odd, r>=1, put N=|V|. A phase g:V->F_p has g(0)=0. Use the full **ordered** bank, namely the F_p-valued reports Dg(a,b)=g(a)+g(b)−g(a+b) for (a,b) in V². This counts symmetric reports according to their ordered addresses; it is not a statement about a symmetry-deduplicated bank.

Modulo the linear gauge, the minimum Hamming distance of this register is **3N−5**. Except on F_5, two distinct registers attain the bound exactly when their phases differ, up to gauge, at one nonzero point. On F_5 there is also the two-point equality class represented, up to nonzero input dilation and output scaling, by the indicator of {2,3}. The extra rank-one class really has distance two from every linear gauge representative. At p=3, r=1 the distance is four; at p=3, r=2 it is 22.

## Upper bound and the sparse calculation

By linearity of D it suffices to find the smallest nonzero weight of Df. A change at x≠0 alone gives three incident lines of ordered pairs, from a=x, b=x, or a+b=x. Each has N entries. They intersect in (x,x),(x,0),(0,x). Since p is odd, the first still reports twice the nonzero changed symbol, while the other two reports cancel. That gives 3N−5.

More generally, let f be supported on k nonzero points. The three incidence predicates have 3kN total incidences and 3k² total pair intersections. Any entry with exactly one incidence is nonzero. An entry with j>=2 incidences removes at most 2 binom(j,2) from the single-incidence lower bound, giving weight at least 3kN−6k², without any assumption about the nonzero symbols.

## Small triangle weight forces a sparse phase

Write epsilon=wt(Df)/N². For a fixed x, put T_x(y)=f(x+y)−f(y). For independent uniform y,z, the values T_x(y) and T_x(y+z) agree unless one of Df(x+y,z) and Df(y,z) fails, an event of probability at most 2 epsilon. Since y and y+z are independent uniform words, the sum of squared frequencies of T_x is at least 1−2 epsilon. Its largest frequency is therefore at least 1−2 epsilon; denote that mode by L(x).

Suppose N>=17 and 0<wt(Df)<=3N−5. Then 6 epsilon<1. Using
`T_(x+x')(y)=T_x(y+x')+T_(x')(y)`,
the union bound ensures all three terms equal their respective modes for at least one y. Thus L is additive and F_p-linear. If f(x)≠L(x), the row with first coordinate x has at least N(1−2 epsilon) failures. The number k of such x consequently obeys
`k <= (3N−5)/(N−6+10/N) < 4`
for N>=17 (the ratio for smaller weight only decreases). Subtract L without changing Df. For k=2 or 3 the sparse bound is already strictly larger than 3N−5. Thus k=1, as claimed.

## Exact small groups and reproduction

The remaining sizes are 3,5,7,9,11,13. At prime size p, any phase with weight at most 3p−5 has some nonzero x with at most two failures in row x, since row zero has no failures and (3p−5)/(p−1)<3. Dilate x to 1 and subtract a linear function to get f(1)=0. The at-most-two failures are then the cyclic jumps of f, so a nonzero phase must be constant on one interval contained in {2,...,p−1} and zero elsewhere. At N=9 normalize at both standard basis points; only six phase values remain free.

~~~js
for(const N of [3,5,7,9,11,13]){
 const p=N===9?3:N,r=N===9?2:1, A=[...Array(N).keys()], bank=[];
 if(r===1)for(let i=2;i<N;i++)for(let j=i;j<N;j++)for(let c=1;c<p;c++)
   bank.push(A.map(x=>i<=x&&x<=j?c:0));
 else for(let u=1;u<729;u++){
   let z=u;bank.push(A.map(x=>{if([0,1,3].includes(x))return 0;const c=z%3;z=(z-c)/3;return c;}));
 }
 const add=(x,y)=>r===1?(x+y)%p:(x%p+y%p)%p+p*((Math.floor(x/p)+Math.floor(y/p))%p);
 let best=Infinity,extra=[];
 for(const f of bank){
  let w=0;
  for(const a of A)for(const b of A)w+=Number((f[a]+f[b]-f[add(a,b)])%p!==0);
  if(w<best){best=w;extra=[];}
  if(w!==best)continue;
  let t=N;
  for(let a=0;a<p;a++)for(let b=0;b<(r===1?1:p);b++)
   t=Math.min(t,A.filter(x=>(f[x]-a*(x%p)-b*Math.floor(x/p))%p!==0).length);
  if(t!==1)extra.push(f.join(','));
 }
 if(best!==3*N-5||extra.length!==(N===5?4:0)||
    extra.some((v,i)=>v!=='0,0,'+(i+1)+','+(i+1)+',0'))throw Error('small rank');
}
~~~

A bank of ordered physical triangle reads inherits the usual unique decoding condition 2 errors + erasures < 3N−5 after normalizing the known phase of each read. This uses the actual signed three-term comparison; no pair histogram can supply the missing register. It is a finite statement at each odd prime, not cross-characteristic compatibility or shtuka descent.
