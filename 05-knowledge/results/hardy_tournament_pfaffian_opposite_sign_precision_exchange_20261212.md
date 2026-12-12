# The opposite Pfaffian sign exchanges the two precision budgets

In [Ramanujan's joint-lift count](https://github.com/eliottcassidy2000/math/blob/569b6ecf38e7cb91a01b680cb60feed4fc2bb267/05-knowledge/results/ramanujan_tournament_pfaffian_joint_all_prime_catalan_lift_20261212.md), put P=1−xz+y, s=3+x²+y²+z², and D₋=s−2P, D₊=s+2P. Let N₋(k,l), N₊(k,l) count triples modulo p^N such that p^k divides the designated defect and p^l divides P, with 1≤k,l≤N.

**Theorem.** At every odd prime,
     
    N₊(k,l) = N₋(min(k,l),max(k,l)).
     
At p=2, N₊(k,l)=N₋(k,l) for k≤3 and N₊(k,l)=0 for all k≥4. This is a local weighted tournament-matrix statement, not extra ordinary binary tilings or a Diophantine classification.

## Opposite-sign local coordinates

Set u=x−z, v=y+1. Then D₊=4+u²+v², and P=−x²+ux+v. Use w=P as the third coordinate, and v=v₀+w with v₀=x²−ux. Completing the square gives the exact identity
     
    (1+x²)D₊ = ((1+x²)u−x³)²+(x²+2)²
                  +(1+x²)(2v₀ w+w²).
     
At p odd, count modulo p with w=0. If x²≠−1, write U=(1+x²)u−x³ and V=x²+2. Then U²+V²=0. If p≡1 mod4 and V≠0, the two solutions are smooth. If x²=−1 (two possibilities only at split primes) the original D₊ in u becomes a linear equation with unit slope, giving one smooth solution each. All remaining solutions are crossings U=V=0, possible exactly when x²=−2. Thus the number of smooth residues is identical to Ramanujan's D₋ count: 2(p−1−r) at split primes, zero at inert primes, where r is the number of roots of x²=−2. At a smooth residue the two equations have independent differentials, so each extra digit of either condition divides the count by p, independent of their order.

At a crossing we have x²=−2, u=2x, v₀=2 modulo p. The coordinates (U,V,w) are invertible there: the first two Jacobian diagonal factors in (u,x) are 1+x² and 2x. Moreover W=(1+x²)(2v₀w+w²) is a coordinate in w with unit derivative and valuation exactly that of w throughout the crossing residue. Hence the two conditions are exactly

    U,V≡0 (mod p),   W≡0 (mod p^l),   U²+V²+W≡0 (mod p^k).

For fixed U,V, a valid W exists precisely when p^min(k,l) divides U²+V²; then there are p^(N−max(k,l)) choices. This is the D₋ crossing with the budgets sorted. The smooth contribution is symmetric in k,l; this finishes the odd-prime proof. For example modulo 81 at p=3 with k=4 and l=1, the minus sign gives 4,374 and the plus sign 1,458. Their agreement at equal precision does not mean equality of the two local schemes.

At p=2 even D₊ and P force x,u,v all even, as the case of odd u,v forces P odd regardless of x. This gives the same count for k≤2 by solving for v in the Pfaffian condition. At k=3 exactly one of u/2,v/2 is odd. If l=1 that costs one bit; if l≥2, P≡v mod4 forces v≡0 and then u≡2 modulo4. Either way it gives the same count as for D₋. At k≥4 the expression 4+u²+v² cannot vanish modulo16, so no lift exists.

The replay directly compares both signs on 121 cells from residue spaces totaling 33,496,355 triples. It does not use either closed count to verify the other.

```js
function counts(p,N){
 const n=p**N,B=Array.from({length:N+1},(_,i)=>p**i);
 function val(x){let k=0;while(k<N&&x%B[k+1]===0)k++;return k;}
 const ret=[0,1].map(()=>B.map(()=>B.map(()=>0)));
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)for(let z=0;z<n;z++){
   const P=1-x*z+y,l=val(P);
   if(!l)continue;
   const k=[val((x+z)**2+(y-1)**2),val(4+(x-z)**2+(y+1)**2)];
   for(let a=0;a<2;a++)for(let i=1;i<=k[a];i++)for(let j=1;j<=l;j++)ret[a][i][j]++;
 }
 return ret;
}
let cells=0,trials=0;
for(const [p,N] of [[2,5],[3,4],[5,3],[7,2],[11,2],[13,2],[17,2],[19,1],[41,1]])for(let M=1;M<=N;M++){
 const [A,B]=counts(p,M);
 trials+=p**(3*M);
 for(let k=1;k<=M;k++)for(let l=1;l<=M;l++){
 const expect=p===2?(k<=3?A[k][l]:0):A[Math.min(k,l)][Math.max(k,l)];
 if(B[k][l]!==expect)throw Error(JSON.stringify({p,M,k,l,b:B[k][l],expect}));
 cells++;
 }
}
const example=counts(3,3).map(X=>X[3][1]);
console.log({cells,trials,example,mod81:counts(3,4).map(x=>x[4][1])});
```
