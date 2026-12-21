# Two named first matches: a count-matrix Jordan law

The [common named-color weight for Boolean first-band support](https://github.com/eliottcassidy2000/abstract-structures/blob/59babfe1eb679b53ee911aabfeb14404c3672d3b/concepts/marked-path-jet-comparison/gilbreath-crown-multicolor-first-band-primary-law.md) has a different count analogue. Use three colors and K sites. For each representative prefix inventory, count suffixes with zero same-color pairs, plus w times the number with exactly one same-color pair **in either of two named colors**, with no other match. The following gives all odd-primary factors, not merely rational eigenvalues.

## Integral local basis at every odd prime

Put C=J−I and E=diag(1,1,0). Sum the terms of degrees 0 and 1 for the inventory action of C+zwE. At an odd prime C is invertible, so this is equivalent to I+w times the differential action of L=C inverse times E. In the three vectors a=e1−e2, b=e1+e2, c=e3, the change of basis has determinant 2 and
```
L(a)=-a,  L(b)=c,  L(c)=0.
```
On the degree-K polynomial version, the differential action is therefore −a partial_a + c partial_b. The transpose convention has no effect on Smith factors.

For every fixed exponent i of a, set n=K−i. The block on a^i b^j c^(n−j), j=0,...,n, is bidiagonal:
```
diagonal: 1-i w
neighbor from j to j-1: j w
```
The block's bipartite support is a path, so each square submatrix with a nonzero determinant has exactly one matching. Consequently, for any odd prime the minimum valuation of an r-minor is the cheapest size-r matching in that weighted path. Take differences of these minima to obtain the primary exponents, and take the multiset union over i. A zero edge has infinite cost. This is an exact integral reduction, with no division by K factorial.

## Immediate consequences

In odd characteristic p, an index i with 1−i w nonzero contributes its full n+1 rank. Otherwise w is nonzero there, and the rank is n−floor(n/p): only the links indexed by j not divisible by p survive. Equivalently the total rank deficit is the sum of 1+floor((K−i)/p) over indices satisfying i w=1 mod p.

At K=8 and weight 3, the rational rank is 45, but the ranks mod 5 and 7 are **42 and 44**. Mod 3 the rank stays 45. At weight 1 the rational rank drops by exactly one at every K>=1, because sector i=1 is a single nonzero nilpotent chain. In particular the count model has a Jordan sector even over Q, unlike the common-weight repair of all three colors. The 2-primary factors are not asserted by this reduction.

## Literal independent count replay

```js
function dim3(K,p,w){
 const E=[];for(let a=0;a<=K;a++)for(let b=0;b<=K-a;b++)E.push([a,b,K-a-b]);
 const idx=new Map(E.map((a,i)=>[a.join(),i])),q=x=>(x%p+p)%p;
 const M=E.map(a=>{
   let D=new Map([["0,0,0,0",1]]);
   for(let i=0;i<3;i++)for(let k=0;k<a[i];k++){
    const F=new Map;
    for(const [s,v] of D)for(let j=0;j<3;j++){
     const r=s.split(",").map(Number);r[j]++;r[3]+=Number(i===j);
     if(r[3]<2&&(i!==j||i<2)){let u=r.join();F.set(u,q((F.get(u)||0)+v*(i===j?w:1)));}
    }D=F;
   }
   const r=Array(E.length).fill(0);
   for(const [s,v] of D){const i=idx.get(s.split(",").slice(0,3).join());r[i]=q(r[i]+v);}
   return r;
 });
 let n=0;for(let c=0;c<M.length;c++){
   let k=M.findIndex((r,i)=>i>=n&&r[c]);if(k<0)continue;
   [M[k],M[n]]=[M[n],M[k]];
   let iv=1;while(iv*M[n][c]%p!==1)iv++;
   for(let i=n+1;i<M.length;i++)if(M[i][c]){let z=M[i][c]*iv%p;for(let j=c;j<M.length;j++)M[i][j]=q(M[i][j]-z*M[n][j]);}
   n++;
 }return n;
}

for(const [K,p,w] of [[8,5,3],[8,7,3],[8,11,3],[8,3,3],[7,3,1],[5,101,1]]){
 let want=(K+1)*(K+2)/2;
 for(let i=0;i<=K;i++)if((1-i*w)%p===0)want-=1+Math.floor((K-i)/p);
 const got=dim3(K,p,w);if(got!==want)throw Error([K,p,w,got,want]);
}
```
