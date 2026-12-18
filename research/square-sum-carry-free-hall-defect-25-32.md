# Two carry-free classes compete for the same square-sum partners

Extend the [CRT isolation theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/ac7b831dc0b3f35321ed57f0ebaea1d8cd137841/abstract-concepts/rule90-square-sum-exact-carry-isolation.md). It tests whether each vertex individually has an available edge. To bound a spanning path we have to assign distinct successors, as in the old marked matrix gluing and Hall tests. There is an extra, exact two-to-one obstruction.

Let the carry-free filter use base 2 and any finite set of odd prime bases. Those odd-base least-digit eligibility tests have joint density d; for base 3 alone, d=2/3. Among the eligible vertices choose A with residue 4 or 25 mod 32. Every carry-free square-sum neighbor of A must lie in B, residue 0 mod 32 and passing the same odd-base tests.

* If x≡4 mod 32 then no odd square can contain its low bit at position 2. An even square with that bit set is 4 mod 32, since it must be the square of twice an odd integer. With no carry, the partner's residue is 0 mod 32.
* If x≡25 mod 32 then x is odd. The partner is even by binary carry-freeness (bit 0 is occupied). The square sum is odd, hence 1 mod 8, so the partner is 0 mod 8. Bits 3 and 4 are also occupied by x, making the partner 0 mod 32.

The densities of A and B are 2d/32 and d/32, exactly by CRT. Orient any spanning path from one endpoint to the other. Its carry-free edges use distinct sources and distinct targets. The eligible source supply is (9d/32)n+O(1), but at least |A|−|B| miss out even before the rest of the path is fitted. Therefore every spanning path on 1,...,n has at most (d/4)n+O(1) carry-free edges. In base 2 this forces at least 3n/4−O(1) edges with a carry, rather than 23n/32−O(1); in bases 2 and 3 it forces at least **5n/6−O(1)** rather than 13n/16−O(1). Constants depend only on the fixed bases. The class 25 in the first-25 atlas is the second source of the same bottleneck as class 4, not an isolated failure at the boundary.

At the finite modulus 96, the bipartite quotient has 18 nonisolated left vertices and a maximum matching of 16. Thus the two-class defect accounts for the entire Hall deficit in that quotient. This does not assert sharpness for actual Hamilton paths.

```js
const report=((B,K)=>{const L=Array.from({length:K},(_,x)=>x),S=new Set(L.map(x=>x*x%K)); const v=(x,y)=>{for(let i=1;i<B;i*=3){if((x%3+y%3)>=3)return false;x=Math.floor(x/3);y=Math.floor(y/3);}return true;};const b=K/B,E=L.map(x=>L.filter(y=>!(x%b&y%b)&&v(x,y)&&S.has((x+y)%K)));const V=L.filter(x=>E[x].length),R={};function aug(x,s){for(const y of E[x])if(!s.has(y)){s.add(y);if(R[y]===undefined||aug(R[y],s)){R[y]=x;return true;}}return false;}const U=V.filter(x=>!aug(x,new Set()));const li=new Set(U),ri=new Set();for(const x of li)for(const y of E[x]){ri.add(y);if(R[y]!==undefined)li.add(R[y]);}return{K,n:V.length,count:Object.keys(R).length,S:[...li],N:[...ri]};})(3,96);
if(report.n!==18||report.count!==16||
 report.S.sort((a,b)=>a-b).join()!=="4,25,36,57"||
 report.N.sort((a,b)=>a-b).join()!=="0,64")throw Error(JSON.stringify(report));
```
