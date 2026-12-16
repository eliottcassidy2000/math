# Two physical residue classes at the mass-optimal modulus

The [mass optimum](https://github.com/eliottcassidy2000/math/blob/07f5d486e41ee013abc5dff06dc74bc2021a1742/research/gilbreath-shift-thirty-wheel-mass-optimum-and-second-strides.md) supplies ten primes and one physical class protecting twelve endpoints and forcing all 23 named extra sites composite. The prime list permits **exactly two** such classes. In prime order the vectors only differ at 31 and 37:
```
(31,20),(37,29) -> (31,16),(37,33).
```
All other named prime residues agree. The odd-start progression residues are 13,208,119,927,303 (the displayed scan) and **40,651,942,447,703**, both modulo **46,291,271,221,910**. Therefore the second progression is disjoint from every test on the first. The first leaves 177 unmarked odd interior sites and the second 178; their remaining sets differ on 19 sites. Neither is asserted to contain a consecutive-prime packet.

Both classes have exactly the same conditional modular mass, so if the objective is the union of allowed starts supported by this prime list, accounting for just the first class misses half of that union. The exact enumeration explicitly keeps physical residues even when their masks coincide or dominate each other. This complements the [unique residue classes at either shortest stride](https://github.com/eliottcassidy2000/math/blob/045dba893e0e14e8d579b2f9590884daebbdb057/research/gilbreath-shift-thirty-shortest-stride-unique-residues.md).

```js
const E=[0,30,62,99,137,167,215,245,275,305,335,365],H=[32,95,161,191,236,242,285,294,312,324,8,20,42,60,75,140,144,152,168,233,272,282,300];
const W=[[5,1],[11,9],[13,12],[17,10],[19,8],[23,14],[29,10],[31,20],[37,29],[131,32]];
const classes=function classes(E,H,W){let A=W.map(([p])=>[p,Array.from({length:p},(_,r)=>r).filter(r=>!E.some(e=>e%p===r)).map(r=>[r,H.reduce((s,h,j)=>s|(h%p===r?1<<j:0),0)]).filter(x=>x[1])]);let ans=new Map();function rec(S,used,B){if(!S){B.sort((a,b)=>a[0]-b[0]);ans.set(JSON.stringify(B),B);return;}let O=null;for(let j=0;j<H.length;j++)if(S>>j&1){let C=A.flatMap(([p,V],i)=>used>>i&1?[]:V.filter(([,m])=>m>>j&1).map(([r,m])=>[i,p,r,m]));if(!O||C.length<O.length)O=C;}for(let [i,p,r,m] of O)rec(S&~m,used|1<<i,[...B,[p,r]]);}rec((1<<H.length)-1,0,[]);return [...ans.values()];};
function bounds(A){
 let m=1n,s=0n;
 for(const [p0,r0] of [[2,1],...A.map(([p,r])=>[p,-2*r])]){
  const p=BigInt(p0),r=BigInt(r0);while((s-r)%p)s+=m;m*=p;
 }
 return [String(s),String(m),Array.from({length:365},(_,i)=>i).filter(i=>!E.includes(i)&&A.every(([p,r])=>i%p!==r)).length];
}
const R=classes(E,H,W).map(bounds).sort();
if(JSON.stringify(R)!==JSON.stringify([["13208119927303","46291271221910",177],["40651942447703","46291271221910",178]]))throw Error("physical classes");
```
