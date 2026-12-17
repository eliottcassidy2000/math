
# One blind cubic apex reads a 12-, 13-, or 14-site 6/12 prime template

Use the four-exception sector: only full gaps 6 or 12, at most four 12s. The width is given. The start P is **not** given. For P≥1000, one exact apex after replacing each prime x by **x³** recovers the entire block. To recover just the gap word, much less than the full integer suffices: divide the apex by 18 and keep one residue modulo **35 for width 12, or 5 for widths 13 and 14**. These moduli are the least that separate the named menus in the single-residue, local-unit model.

The prior [mod-35 observer](https://github.com/eliottcassidy2000/math/blob/d476da250e14194c366c4c68c5546429a5706032/research/gilbreath-four-exception-prefix-mod35-and-eta-apex-classification.md) read the **starting prime's residue**. Here the residue belongs to the **apex itself**; no start coordinate or shallow row is supplied. The [eleven-site blind cubic read](https://github.com/eliottcassidy2000/math/blob/31f8dddc2842d08bd82312ff6f3a167df151e3bd/research/gilbreath-eleven-site-cubic-apex-blind-start-formal-separation.md) is a related finite-menu test with a different transform and domain.

| Width | Masks in order | Apex/18 residues in the same order |
|---|---|---|
| 12, mod 35 | 141,282,354,564,708,785,1094,1416 | 30,26,8,33,18,3,28,6 |
| 13, mod 5 | 282,564,708,1416 | 1,3,0,2 |
| 14, mod 5 | 564,1416 | 3,2 |

**Why it works.** On each fixed offset word, every eventual cell comes from taking signed differences of the first three moments. Choose sign by the first nonzero moment. With x=P+c, the corresponding raw polynomial cell is 3m₁P²+3m₂P+m₃. Substituting P=1000+q gives nonnegative coefficients at every fold in all fourteen words, so these formulas hold on the entire stated integer half-line. At the apex every coefficient is divisible by 18. The residue checks evaluate the remaining polynomial only at starts where none of its marked sites vanishes at a prime dividing the read modulus. These are valid local constraints on any promised prime block starting above the modulus. Once the mask is identified, the polynomial is strictly increasing for P≥1000, so the exact value identifies the actual start as well.

For 13 sites the two flat-in-quadratic words 564 and 708 have the same stable square apex 72 (for the unscaled square). Their raw cubic apices are 216P−191808 and 216P+191808: the unmarked formal values can still agree across a shift of 1776. At a prime placement both starts are 2 mod 5, which forbids that shift. Thus this is not a general theorem that a higher degree automatically repairs a formal collision. It uses the arithmetic input promise, and the entire 13-/14-site menu is still only admissible.

## Sieve increment: actual maximum twelve through 10 trillion

The four 13-site templates were tested for starts above 5·10^12 through 10^13. None had even all thirteen *marked* sites prime, before checking consecutivity. The [earlier actual census](https://github.com/eliottcassidy2000/math/blob/2f00e0ebf9e96bdf427e16cc7711d2f34a981e7e/research/fermat-gilbreath-actual-twelve-four-exception-five-trillion.md) excludes thirteen up to the lower boundary. Therefore the exact consecutive-prime maximum for starts through 10^13 is still **12**; the all-height bracket is **12–14**. This is not a prime-2 wall statement.

To reproduce the sieve, reuse the exact functions up to `let T=[]` in the [eleven-site replay](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md), then run:
```js
const L=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96],[0,6,12,24,30,36,42,54,66,72,84,90,96],[0,6,12,18,30,36,42,48,60,72,78,90,96]];
for(let i=5;i<10;i++) for(const x of L)
 if(search(x,i*1e12+1,(i+1)*1e12).length)throw Error("unexpected marked tuple");
```

## Decoder replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function menu(n) {
 const W=[];
 for(let m=0;m<1<<(n-1);m++){
  if(m.toString(2).replaceAll("0","").length>4)continue;
  const L=[0];for(let i=0;i<n-1;i++)L.push(L.at(-1)+6+6*(m>>i&1));
  if(![5,7,11,13,17,19].every(p=>new Set(L.map(x=>x%p)).size<p))continue;
  let R=L.map(x=>[x,x*x,x*x*x]);
  while(R.length>1)R=R.slice(1).map((a,i)=>{
   let D=a.map((x,k)=>x-R[i][k]);if((D.find(x=>x)??0)<0)D=D.map(x=>-x);
   const [u,v,w]=D;
   if(Math.min(3*u,6000*u+3*v,3000000*u+3000*v+w)<0)throw Error("chamber");
   return D;
  });
  const [u,v,w]=R[0],A=[u/6,v/6,w/18];
  if(A.some(x=>!Number.isInteger(x))||A[0]<0||2000*A[0]+A[1]<=0)throw Error("inverse");
  W.push({m,L,A});
 }
 return W;
}
const residues=(W,M)=>W.map(({L,A})=>[...new Set(Array.from({length:M},(_,i)=>i)
 .filter(i=>L.every(x=>gcd(x+i,M)===1))
 .map(i=>(A.reduce((s,c)=>(s*i+c)%M,0)+M)%M))].sort((x,y)=>x-y));
const expected=[[30,26,8,33,18,3,28,6],[1,3,0,2],[3,2]];
for(const [i,n] of [12,13,14].entries()){
 const W=menu(n),M=n===12?35:5,R=residues(W,M);
 if(R.some(v=>v.length!==1)||R.flat().join()!==expected[i].join())throw Error("labels");
 for(let k=2;k<M;k++){const A=residues(W,k).flat();
  if(new Set(A).size===A.length)throw Error("not minimal: "+k);}
}
```
