# A single geometric progression suffices at mass seven if five widths are allowed

The [four-width theorem](https://github.com/eliottcassidy2000/math/blob/28c9564f7a9f7b09b89893ca04c18e14a5a11672/research/gilbreath-reset-geometric-progression-minimum-nine.md) is sharp as stated. Dropping the four-width cap changes the answer. In units of D, the equal-mass histograms are
```
positive: [1, 8,8,8, 16,16,16]
negative: [2,2,2, 64,64,64,64].
```
The coefficient difference P=1−3X+3X³+3X⁴−4X⁶ vanishes at 1 and doubly at 1/2. Thus the two reset coefficients coincide. Seven is the minimum over arbitrary rational progressions and support, and this is the unique mass-seven pattern up to scaling and sign.

Remove common entries and normalize the minimum exponent to zero. For r=A/B>1 reduced, the leading coefficient is divisible by A² since (AX−B)² divides P in Z[X]. Its absolute value is at most m−1: if one side sits entirely at one width, the strictly convex moment curve (t,t log t), t=1/width, excludes a collision with the other side. For m≤7 it follows that r=2.

Scan coefficients from lowest exponent to highest using Horner states q,r for the reversed polynomial and its derivative, both evaluated at 2. Appending a coefficient c gives (2q+c,2r+q). Keep separate budgets a,b for positive and negative mass. If k more coefficients complete a collision, dividing the two terminal Horner identities by 2^k gives q=−Σ c_j/2^j and r=Σ j c_j/2^(j+1), with j starting at 1. Thus 2|q| and 4|r| are both bounded by the total remaining mass. No width cutoff is needed.

Exact replay below. It suffices to check equal budgets m=1..7. There are no genuine zero-coefficient self loops except at q=r=0; leading zeros are normalized away and once a nonzero polynomial reaches q=r=0 with equal partial masses it already gives a smaller collision. No such intermediate collision occurs at these budgets before the terminal one. More explicitly, after any nonzero transition, the next two zero steps cannot form a cycle unless q=r=0 (the linear zero update has only eigenvalue 2); excluding zero self loops makes the predecessor traversal acyclic. A found polynomial is not a realization by an actual prime-gap tape.

```js
function solve(m){
 const start=[0,0,0,0], pending=[start], S=new Map;
 for(let j=0;j<pending.length;j++){
  const [q,r,a,b]=pending[j], key=pending[j].join();
  for(let c=-(m-b);c<=m-a;c++){
   if(!j&&c<=0)continue;
   const n=[2*q+c,2*r+q,a+Math.max(c,0),b+Math.max(-c,0)];
   const rem=2*m-n[2]-n[3], k=n.join();
   if(2*Math.abs(n[0])>rem||4*Math.abs(n[1])>rem||k===key)continue;
   if(!S.has(k)){S.set(k,[]);pending.push(n);}
   S.get(k).push([key,c]);
  }
 }
 const read=k=>k===start.join()?[[]]:(S.get(k)??[]).flatMap(([p,c])=>read(p).map(x=>[...x,c]));
 return read([0,0,m,m].join());
}
for(let m=1;m<=7;m++)if(JSON.stringify(solve(m))!==(m===7?'[[1,-3,0,3,3,0,-4]]':'[]'))throw Error(m);
```
