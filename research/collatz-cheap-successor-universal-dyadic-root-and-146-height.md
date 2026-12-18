# One marked 2-adic root controls all cheap Collatz successor exponents

The [146 shared unit-clock search](https://github.com/eliottcassidy2000/math/blob/041002b7592c75a82eed51fac0e345edf0238c43/research/littlewood-collatz-146-four-ideal-targets-shared-ternary-clock.md) and its [sharper dyadic criterion](https://github.com/eliottcassidy2000/math/blob/addabe7f361a42d17acbca3dd5f9b96ba9349004/research/collatz-146-shared-phase-exact-dyadic-pin-criterion.md) act on prospective norm representatives. The complementary source chart has a universal comparison across exponents, before any representative is found.

For even c≥6 on the cheap-gap rail, let C=2^c, D=(C+3)/7, N=(47C+253)/63, and keep the same root Y through the comparison. The dyadic pin 2^(c/2+3)|X in X²−DY²=N requires

    C(9Y²+47)+(27Y²+253) = 0 mod 64C.

Conversely this congruence is precisely the dyadic divisibility needed for (DY²+N)/2^(c+6) to be integral. Read first mod 64: it forces Y²=57 mod 64, hence 9Y²+47=48 mod 64. Substituting back gives the exact equivalent condition

    27Y²+253 = 16C mod 64C.

In particular v₂(27Y²+253)=c+4: the exponent is encoded by one marked 2-adic root, not an independent sign at each rung.

Let s be the square root of −253/27 in Z₂ congruent to 1 mod 4 (the radicand is 1 mod 8). The two branches of the last equation modulo 2^(c+5) are

    ±[s + 2^(c+3) (27s)^(-1) mod 2^(c+5)],

using the inverse mod 4 in the bracket. Indeed adding 2^(c+3)u changes 27s² by 16C·27su mod 64C; higher terms vanish. The two branches are exhaustive by the four-root law at precision c+6 and projection down one digit. In particular any two distinct exponents c<c' on the *same sign* branch have root difference of valuation exactly c+3, regardless of other lifts: from the two square equations the square difference has valuation c+4, and the sum has valuation one. This is an exact refinement cost in one common frame.

## An explicit floor at 146

Intersect the two branches mod 2^151 with Y=0 mod 9 and Y²=1 mod 7. The resulting four classes in ascending order modulo M=63·2^151 are
```
4595160853718711550261425189052608514905681451
72476214552403122026886017161220128849762636245
107356994728547822986458014989416258334463438379
175238048427232233463082606961583778669320393173
```

Write Y=v+jM on each rail. Testing square residues of D Y²+N at *every prime from 5 to 97* gives first j respectively
```
11685588   2784937   5274932   6488976
```
Since the omitted dyadic scale is a square, this is equivalent to testing the divided norm. Thus an actual start x₀=(16Y²−9)/63 obeys
```
x₀ ≥ 63701564492175693627253701200231652561755552589086752429410273501919736782754921915466367832764960005880505.
```
This is a 355-bit start floor, not an integer witness at the floor. The underlying four ideal comparisons remain open.

Exact wheel replay below. The first admissible j is computed in increasing order, not estimated from the count of allowed residues.

```js
function rails(c){
 let C=1n<<BigInt(c), M=32n*C, n=M*2n, a=16n*C-253n;
 let R=[1n];
 for(let m=2n;m<n;m*=2n)R=R.flatMap(r=>[r,r+m]).filter(r=>(27n*r*r-a)%(2n*m)===0n);
 const roots=[...new Set(R.map(x=>(x%M).toString()))].map(BigInt);
 const period=M*63n, all=[];
 for(const v of roots)for(let j=0n;j<63n;j++){
   const y=v+j*M;if(y%9n===0n&&y*y%7n===1n)all.push(y);
 }
 all.sort((a,b)=>a<b?-1:1);
 const y=all[0],x=(16n*y*y-9n)/63n;
 return {period,roots,all,x,bits:x.toString(2).length};
}
const r=rails(146), C=1n<<146n,D=(C+3n)/7n,N=(47n*C+253n)/63n;
const ps=[];for(let p=5;p<=97;p++){
  let ok=true;for(let i=2;i*i<=p;i++)if(p%i===0)ok=false;
  if(ok)ps.push(p);
}
const board=r.all.map(v=>ps.map(p=>{
  const P=BigInt(p),sq=new Set(Array.from({length:p},(_,j)=>BigInt(j*j)%P));
  return [p,Array.from({length:p},(_,j)=>{
    const y=(v+BigInt(j)*r.period)%P;
    return sq.has((D*y*y+N)%P);
  })];
}));
const answer=[];
for(const rules of board){
  const W=5*11*13*17*19;
  const weak=rules.filter(([p])=>W%p===0), strong=rules.filter(([p])=>W%p!==0);
  const offs=Array.from({length:W},(_,j)=>j).filter(j=>weak.every(([p,a])=>a[j%p]));
  let hit=null;
  search:for(let j=0;j<12000000;j+=W)for(const o of offs){
    const t=j+o;if(strong.every(([p,a])=>a[t%p])){hit=t;break search;}
  }
  answer.push(hit);
}
if(answer.join()!=="11685588,2784937,5274932,6488976")throw Error(answer);
```
