# Theta Tate towers can share any prescribed initial range of length counts

[Unbounded fixed-cuff basket](https://github.com/eliottcassidy2000/math/commit/4a3c4322d3730908d422a9876f21c550ae0dda93) · [Corank-one sign genus and determinant 143](https://github.com/eliottcassidy2000/math/commit/6992c8211eb674c8aa7c978030d635379ce22897) · [Atlas: pointed polarization](https://github.com/eliottcassidy2000/abstract-structures/commit/58ab18fbda82de91300bee5d291f904976ab9482).

In the pure uniformizer theta construction, there are arbitrarily large families on the same underlying product of Tate curves with identical paired towers, the same named shortest vector, and identical counts of lattice vectors throughout as long an initial interval of positive lengths as desired. Despite this, knowing the first length outside that named line fixes the entire theta polarization once the determinant is known. A different low-cost mark, one shared cuff length, gives at most two candidates but can still collide: its first pointed local collision is at determinant 167.

## Delay the first length that separates an arbitrarily large family

Let a be a product of k distinct odd primes. Choose the 2^(k−1) representatives b with 0<b<a/2 and b≡±1 independently at all primes dividing a. For an integer C>a take
```
c_b = C+(b²−1)/a,    Q_b=[[a,b],[b,c_b]],    det Q_b=a C−1.
```
All theta edge lengths (a−b,c_b−b,b) are positive. The marked local isometries are exactly the sign choices (see the linked corank-one criterion), giving matching complete paired Tate towers even after naming the same e1 in the quotient period module. And gcd(a,b)=1, so each Gram matrix has Smith form (1,aC−1); the underlying unpolarized pure-period quotient is the same product with periods pi and pi^(aC−1).

For y=±1 in the norm Q_b(x,y), the least value is c_b because |b|<a/2. For |y|≥2, completing the square bounds the norm below by 4(c_b−b²/a)≥4c_b−a>c_b. Thus the shortest line is unique (since c_b>a), and the first length of a vector independent of it is exactly c_b. It differs for every b. Until the smaller of the two first independent lengths, the two spectra consist solely of a x² from y=0, with multiplicity two for x≠0. At that smaller length the count increases for exactly one form, including if an axial vector also has that length. Therefore the first differing vector count for any distinct pair is exactly min(c_b,c_b'). Raising C proves the arbitrarily long common prefix, with floor(sqrt((C−1)/a)) common occupied positive lengths. For a=105,C=10000 the four first independent lengths are 10000, 10008, 10011, 10016 (the cross-terms are 1,29,34,41). All four share their first nine occupied positive lengths.

More generally sort any theta's three edge lengths as x≤y≤z. The first lattice minimum is a=x+y and its first independent one is c=x+z, using the same reduction with b=x. If the shortest minimum is tied, the second successive minimum is counted with its multiplicity and can equal a. Then x=√(ac−D), y=a−x, z=c−x, so these two successive minima and the determinant recover all three lengths exactly. This is a statement about lattice norms, not a claim about global heights.

## A shared cuff leaves at most two candidates, first collision 167

Given D, shortest length a and a cuff length d (with no requirement on where that cuff sits in sorted order), there is at most one graph in which d is among the two smallest edges: the other of those two is a−d, and the third is determined by D=d(a−d)+a z. There is at most one graph in which d is largest: the other two have sum a and product D−da. A tie does not add a candidate.

For an actual local collision with a shortest vector marked, the previous minimality reduction applies. If D≤167 then a≤14 by D≥3a²/4. Two primary components on which sign matters are necessary, so a=12 is the only candidate; cross-terms are b=1 and 5. With the complementary length C in the first form, the cuff multisets are (1,11,C−1) and (5,7,C−3), with C≥12. There is no shared cuff before C=14, when C−3=11. At C=14 the two graphs are (1,11,13) and (5,7,11), at determinant 167. Both have shortest length 12 and a shared cuff of length 11; the first independent lengths are 14 and 16. Marking the cuff here means separately retaining its numerical length, not identifying an additional oriented independent cycle in the Tate modules.

## Integer replay

```js
let common=0, hits=[];
const primary=n=>{const out=[];for(let p=2;p<=n;p++){if(n%p)continue;let q=1;while(n%p===0){n/=p;q*=p;}out.push(q);}return out;};
for(let a=2;3*a*a<=4*167;a++)for(let b=1;2*b<=a;b++)for(let c=a;a*c-b*b<=167;c++){
 const D=a*c-b*b;
 for(let d=b+1;2*d<=a;d++){
  if((D+d*d)%a)continue;
  const e=(D+d*d)/a, A=[b,a-b,c-b],B=[d,a-d,e-d];
  if(e<a||!A.some(x=>B.includes(x))||!primary(a).every(q=>(b-d)%q===0||(b+d)%q===0))continue;
  hits.push([D,A,B]);common++;
 }
}
if(JSON.stringify(hits)!=='[[167,[1,11,13],[5,7,11]]]')throw Error(JSON.stringify(hits));
const a=105,C=10000, spectra=[];
for(const b of [1,29,34,41]){
 const c=C+(b*b-1)/a;
 const norms=new Map;
 for(let x=-20;x<=20;x++)for(let y=-3;y<=3;y++){
  const L=a*x*x+2*b*x*y+c*y*y;
  if(L<C)norms.set(L,1+(norms.get(L)||0));
 }
 if(norms.size!==10||norms.get(0)!==1||[...norms].some(([L,n])=>L>0&&(Math.sqrt(L/a)%1!==0||n!==2)))throw Error('prefix');
 spectra.push(c);
}
console.log(common,spectra);
```
