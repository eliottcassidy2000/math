# Matching clean-wheel moments forces alternating paired rates

**Proved.** In the [inverse hazard-polynomial problem](https://github.com/eliottcassidy2000/math/blob/a3c3824d6f7d948f5a84c411db36e3f143a47ab7/research/gilbreath-clean-tail-inverse-hazard-polynomial.md), write D_A(t)=prod(1−ta) for a finite bank A of positive rates. Take all rates strictly below 1/m. If two different banks give equal D at t=1,...,m, their signed cumulative rate inventories must change sign at least m times. Consequently:

- If each has exactly m+1 distinct rates, there can be no common rate. Merge the rates in increasing order. Their names necessarily form **alternating adjacent pairs**, AB BA AB BA ... or its reversal of labels.
- For triples matching D(1),D(2), the only merged label pattern is **ABBAAB** or **BAABBA**. In the first case D_A(t)>D_B(t) for every legal later read t>2. In particular when a three-site read is legal, the first bank's complete-clearance probability is *smaller*.
- An exact extension of the [earlier prime-triple census](https://github.com/eliottcassidy2000/math/blob/300a790270ca81107303f13c74913fcfb7ef7b03/research/gilbreath-collision-free-matched-moment-clearance-gates.md) to all 2,218,636 triples of the 238 primes in (335,2011] still finds no matched first-two-moment pair for the eleven-mark wheel. This does not exclude a collision beyond 2011.

The structural restriction uses the same address-preservation idea as the [equal-mean atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9bbcf05c433fad0f06dbb56e3218135b75fb8871/abstract-concepts/equal-mean-wheel-hazard-balancing.md), but reads several moments together rather than pricing one balancing move.

## Sign-change proof

Cancel common rates and let C(s) be the number of A rates greater than s minus the number of B rates greater than s. Using log(1−ta)=−integral from 0 to a of t/(1−ts), matching at j=1,...,m says
```
integral C(s)/(1−js) ds = 0  for every j=1,...,m.
```
The m rational kernels span every numerator polynomial of degree at most m−1 over the common denominator prod_(j=1)^m(1−js). Indeed their cleared numerators are independent by evaluating at s=1/j. The denominator is positive on the rate range. If C has at most m−1 sign changes, place a root in each gap between opposite nonzero signs and choose the sign of the resulting polynomial to match C. Its integral against C over the denominator is strictly positive, a contradiction.

For same-size banks of m+1 distinct rates, C starts and finishes at zero. Each nonzero sign run needs at least two rate events (enter and exit). Its at least m+1 runs therefore use all 2(m+1) events with exactly two per run, and opposite signs in consecutive runs. This proves the paired pattern.

For any legal t>m, in the tightly paired case subtract a linear combination of the m old kernels from 1/(1−ts), making the difference vanish at the m chosen separating cuts. Such a combination exists by interpolating its numerator at the cuts. The resulting rational function has an m-degree numerator with these roots. Its leading coefficient is positive: at s=1/t its numerator equals prod_(j=1)^m(1−j/t)>0, and all roots lie below 1/t. Thus its sign agrees with the last sign of C everywhere if that sign is positive, and opposes C everywhere otherwise. The subtracted terms integrate to zero. This determines the sign of log D_A(t)−log D_B(t), with the overall minus from the integral identity. In the triple pattern ABBAAB, the last sign of C is negative, hence D_A(t)>D_B(t). At t=3 the alternating inclusion-exclusion sign gives the claimed opposite order of clearance.

As a small admissible-rate example take denominators A=(14,16,78), B=(12,26,40), not all actual shift-30 prime denominators. They give D(1)=55/64 and D(2)=19/26. Their clearance gap from three live sites is 6(1/12480−1/17472)>0 in favor of B.

## Exact finite census

All integer products in this range are below JavaScript's exact integer limit. Hashing only places records; equality is checked on the four reduced numerator/denominator integers when hashes match. Triples use different primes within each bank.

```js
const gcd=(a,b)=>{while(b){const c=a%b;a=b;b=c;}return a;};
function search(A){
 const n=A.length,L=1<<Math.ceil(Math.log2(Math.max(16,n*(n-1)*(n-2)/4))),mask=L-1;
 const T=new Uint32Array(L),H=new Uint32Array(L);
 const vals=(a,b,c)=>{
  let V=a*b*c,X=(a-1)*(b-1)*(c-1),Y=(a-2)*(b-2)*(c-2),g=gcd(X,V),h=gcd(Y,V);
  return [X/g,V/g,Y/h,V/h];
 };
 let count=0;
 for(let k=2;k<n;k++)for(let j=1;j<k;j++)for(let i=0;i<j;i++){
  count++;
  const a=A[i],b=A[j],c=A[k],V=a*b*c,X=(a-1)*(b-1)*(c-1),Y=(a-2)*(b-2)*(c-2),g=gcd(X,V),h=gcd(Y,V);
  const x=X/g,y=V/g,z=Y/h,w=V/h;
  let hash=2166136261;for(const v of [x,y,z,w]){hash=Math.imul(hash^v,16777619);hash^=hash>>>13;}
  let key=hash&mask;
  while(T[key]){
   if(H[key]===(hash>>>0)){const t=T[key]-1,u=t&1023,v=t>>>10&1023,r=t>>>20;
    const [l,m,q,s]=vals(A[u],A[v],A[r]);
    if(x===l&&y===m&&z===q&&w===s) return [count,[A[i],A[j],A[k]],[A[u],A[v],A[r]],[x,y,z,w]];
   }key=(key+1)&mask;
  }
  T[key]=1+i+(j<<10)+(k<<20);H[key]=hash>>>0;
 }
 return [count];
}
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d);

const A=Array.from({length:1676},(_,i)=>i+336).filter(prime).map(p=>p-11);
if(A.length!==238||search(A).join()!=="2218636")throw Error("prime scan");
function fraction(A,t) {
 const n=A.reduce((z,x)=>z*(x-t),1),d=A.reduce((z,x)=>z*x,1),g=gcd(n,d);
 return [n/g,d/g];
}
const L=[14,16,78],R=[12,26,40];
if(fraction(L,1).join()!==fraction(R,1).join()||fraction(L,2).join()!==fraction(R,2).join())
 throw Error("example");
if(fraction(L,3)[0]/fraction(L,3)[1]<=fraction(R,3)[0]/fraction(R,3)[1])
 throw Error("sign");
```

These statements are about conditional CRT rates, not the existence or frequency of actual prime packets.
