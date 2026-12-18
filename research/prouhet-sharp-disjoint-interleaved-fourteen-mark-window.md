# Fourteen Prouhet marks fit in a shared 19-slot window with disjoint supports

There are three different slot costs for the universal second-moment switches. The [separate-window theorem](https://github.com/eliottcassidy2000/math/blob/821295022002034bb132c66caa8340554adb5ded/research/prouhet-universal-14-mark-sharp-second-moment-switch.md) needs 21 slots at 14 marks. The [overlaid alternatives](https://github.com/eliottcassidy2000/math/blob/3d237ff746fb046f009d04e416ce6efd038bfdb0/research/prouhet-sharp-overlaid-second-moment-window.md) need only 12 slots but share writable positions. Between those models, impose that the two supports be disjoint while their spans may interleave. Then **19 slots is sharp at 14 marks**. The two edits are independently writable: either or both may be applied. This does not assert that additional histograms in a different radix are preserved.

Use positive and negative supports, respectively:
```
first:  {3,4,14}       {0,10,11}
second: {2,6,12,18}    {1,7,13,17}
```
The first two moments agree within each row, and all fourteen marks are distinct. To obtain the jump gcd in every base b≥2, write [m]=1+b+...+b^(m−1). The first jump polynomial factors as (z−1)^3(z+1)(1+z+z²)(1+z+...+z^8): equivalently its quotient is [2][3][9]. The second jump is z(z−1)^3[5]_z[11]_z: its quotient is b[5][11]. Indeed its steps are 1,5,11, translated one position. (The first quotient factorization can also be checked from its coefficients 1,3,6,9,11,12,12,11,9,6,3,1.) All lengths 2,3,9 are individually coprime to 5 and 11, and [m]≡1 mod b. Therefore the numerical gcd of the quotients is one, and the jumps have gcd (b−1)^3.

## Width lower bound

At fourteen total marks the sharp mark theorem forces one six-site and one eight-site template. Enumerate every trimmed pair of disjoint equal-moment supports and place it at every possible translation within a physical window. A width-18 library would in particular give jump gcd one at radix two. The exhaustive check finds none. At width 19 the radix-two check leaves three placements: two are reflections of the displayed all-base pair; the remaining placement fails at radix 9 and is not universal. Thus up to reflecting the window and reversing template signs the all-base width-19 optimum is unique.

```js
function census(n,w){
 const M=new Map(), out=[];
 for(let s=1;s<(1<<n);s++){
  const A=[];for(let i=0;i<n;i++)if(s>>i&1)A.push(i);
  if(A.length!==w)continue;
  const k=[A.reduce((s,x)=>s+x,0),A.reduce((s,x)=>s+x*x,0)].join();
  const t=M.get(k)??[];
  for(const [u,B] of t)if(!(s&u)&&((s|u)&1)&&((s|u)>>(n-1)&1))out.push([A,B]);
  t.push([s,A]);M.set(k,t);
 }
 return out;
}

function pairCensus(W){
 const A=[],B=[];
 const jump=([x,y])=>Math.abs(x.reduce((s,i)=>s+2**i,0)-y.reduce((s,i)=>s+2**i,0));
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let w=7;w<=W;w++)for(const k of [3,4])for(const [a,b] of census(w,k)){
  const j=jump([a,b]);if(k===4&&j%3===0)continue;
  for(let s=0;s+w<=W;s++){
   const x=a.map(i=>i+s),y=b.map(i=>i+s),z=x.concat(y).reduce((t,i)=>t|(1<<i),0);
   (k===3?A:B).push({x,y,z,j:j*2**s});
  }
 }
 const out=[];for(const a of A)for(const b of B)if(!(a.z&b.z)&&gcd(a.j,b.j)===1)out.push([a,b]);
 return out;
}
if(pairCensus(18).length!==0||pairCensus(19).length!==3)throw Error('packed width');

const J=(a,b)=>a.x.reduce((s,i)=>s+b**BigInt(i),0n)-a.y.reduce((s,i)=>s+b**BigInt(i),0n);
function g(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
const bad=pairCensus(19).filter(([a,b])=>g(J(a,9n),J(b,9n))!==8n**3n);
if(bad.length!==1)throw Error('uniqueness');
```

The 19-slot library gives a single window with two disjoint reversible write sets. In the integer mixing argument one may use either template for an individual Fourier mode, as for overlaid alternatives, or impose both edits as independent involutions on the shared window because the supports do not intersect. No prime-weighted main term is claimed.
