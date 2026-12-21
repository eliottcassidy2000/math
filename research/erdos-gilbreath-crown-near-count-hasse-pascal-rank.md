# Pascal thresholds for relaxed crown inventory counts in characteristic dividing the colors

Extend [the one-match rank law](https://github.com/eliottcassidy2000/math/blob/6db655bc2cddbc11b5cf2b317235b6b54282dc35/research/erdos-gilbreath-crown-near-inventory-count-primary-law.md). Fix a representative prefix inventory in m colors on K sites and count suffixes of each inventory allowing at most t same-color matches. Let p divide m. For every t<p, and for every t=p^r−1, the modular rank has an exact Pascal-digit law. Assume 0<=t<K; if t>=K the rank is one because every suffix is allowed.

Define e as follows:
* If t<p, use s=(K−1) mod p. Set e=0 when s>=t, and e=s+1 otherwise.
* If t=p^r−1, use s=(K−1) mod p^r. Set e=0 when s=t, and e=s+1 otherwise.

Then the rank over F_p is
```
sum over 0<=b<=K with binomial(b,e) != 0 mod p
    of binomial(K-b+m-2,m-2).
```
Thus the active monomials are exactly those whose y-exponent contains the base-p digits of e. In particular for three colors, allowing two matches at eight sites gives rank 12 mod 3, rather than the full 45 obtained when allowing just one. With K=14 and t=8 in characteristic three, e=5 and just b=5,8,14 contribute, giving rank 18.

## Proof by divided powers

In characteristic p dividing m, J is rank one with J²=0. Write A(z)=J+(z−1)I. On the degree-K polynomial representation, transpose of the representative-prefix inventory action, factor out the invertible action of A(0). The remaining substitution comes from (1−z)(I−zJ/(1−z)). Take the sum of coefficients through degree t. If H_j denotes the j-th Hasse shear operator x^j times the j-th divided derivative with respect to y, the remaining operator, up to the global sign (−1)^t, is
```
sum for j=0..t of binomial(K-j-1,t-j) H_j.
```
Indeed extracting the cumulative coefficients from the j-th shear term means taking coefficient z^(t−j) in (1−z)^(K−j−1). The operators satisfy H_e H_k=binomial(e+k,e)H_(e+k), by the literal binomial action on monomials.

For t<p, Lucas gives the indicated first nonzero coefficient e: before the first borrow j=s+1, the low digit s−j is too small for t−j; if s>=t there is no initial obstruction. Every remaining j<p contains the single digit e. For t=p^r−1 write K−j−1=(K−t−1)+(t−j). A coefficient is nonzero precisely when this addition has no carries. The low r digits of K−t−1 are e if s<t and are zero if s=t; the r digits of t−j are the complement of the digits of j. Thus the nonzero coefficient indices are exactly the digitwise supermasks of e within the window. In either case H_j factors as H_e H_(j−e) divided by a unit. The residual linear combination has a nonzero constant term and is invertible because all positive Hasse powers strictly lower the y-exponent. Rank is therefore exactly rank(H_e), which is the stated monomial count.

This is a count-matrix statement, not the Boolean support relaxation and not prime adjacency. No one-term Hasse reduction is asserted for arbitrary t: at p=3,K=10,t=3 the nonzero Hasse indices are 1,2,3, and index 3 does not contain index 1 digitwise.

```js
function dim3(K,p,t){
 const E=[];for(let a=0;a<=K;a++)for(let b=0;b<=K-a;b++)E.push([a,b,K-a-b]);
 const idx=new Map(E.map((a,i)=>[a.join(),i])),q=x=>(x%p+p)%p;
 const M=E.map(a=>{
   let D=new Map([["0,0,0,0",1]]);
   for(let i=0;i<3;i++)for(let k=0;k<a[i];k++){
    const F=new Map;
    for(const [s,v] of D)for(let j=0;j<3;j++){
     const r=s.split(",").map(Number);r[j]++;r[3]+=Number(i===j);
     if(r[3]<=t){let u=r.join();F.set(u,q((F.get(u)||0)+v));}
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

for(const [K,p,t,r] of [[8,3,2,12],[10,3,8,40],[14,3,8,18],[15,3,8,28],[7,3,2,21],[8,3,1,45]])
 if(dim3(K,p,t)!==r)throw Error([K,p,t,r,dim3(K,p,t)]);
```
