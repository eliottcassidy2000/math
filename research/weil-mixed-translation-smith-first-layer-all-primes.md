# First mixed Smith layer at every prime and degree cutoff

[Euler's binary first layer](https://github.com/eliottcassidy2000/math/blob/764e8b025b25ed17786200d85d4e64f7505c60a4/research/euler-project11-mixed-smith-first-layer-all-cutoffs.md) extends to any prime p and any number r of unit translation steps, with one p-divisible step. Multiple divisible steps also have a closed answer at complete p² degree blocks. This is the ordinary integral polynomial model for Project 11, not a higher Witt gluing result.

Let N be the degree cutoff (degree strictly below N), write N=pM+R with 0≤R<p, and suppose 0≤r<p. Put a=p−r, c=max(0,R−r). For one p-divisible step of valuation s, the number of Smith factors of valuation s is exactly

    a(M−floor(M/p)) + c − min(a, M mod p + 1[c>0]).

With t p-divisible steps and valuations totaling s, if N is divisible by p² and 0≤r,t<p, the number of valuation-s factors is

    (N/p²)(p−r)(p−t).

If r≥p or t≥p the first layer at s vanishes, since the corresponding reduced operator is nilpotent of index p. This counts the first possible layer only, not the complete integral Smith list. At p=2,r=1,t=1 the arbitrary-cutoff formula is floor(N/4).

## Strip the scalar and retain the Artin–Schreier block

For a step b divisible by p, Δ_b/b=D U_b(D) where D is differentiation and U_b has constant 1 and integral coefficients b^j/(j+1)!, by the factorial valuation inequality. It is a commuting invertible endomorphism on each truncation since D strictly lowers degree. This works at p=2 too; U_b need not reduce to the identity, only to a unit. Mod p each unit step is Δ_1 times a polynomial in Δ_1 with nonzero constant; Δ_1^p=0. Thus the number at valuation s is the rank of D^t Δ_1^r modulo p.

Put y=x^p−x. The monic degree basis y^m(x)_i for 0≤i<p preserves the truncation. Δ_1 leaves y fixed and lowers the falling factorial, so its r-th image is spanned by y^m times each polynomial in x of degree <a, for m=0,…,M−1, plus c terms at m=M. In this coordinate D acts as ∂_x−∂_y. The operator separates the y-exponents into p-blocks since y^p is killed by D.

In a complete block use a formal y-coordinate modulo y^p. The change of basis (x+y)^i y^j, 0≤i<a, 0≤j<p, is invertible by triangularity in x and does not leave the degree range in x or the quotient in y. The differential kills x+y and sends y to −1, so D^t has rank a(p−t) there. For an incomplete block with h=M mod p complete rows and a possible partial top row, use homogeneous degree in x and y internal to that block. For degree d<p, the kernel of D in the full homogeneous space is the line spanned by (x+y)^d; every coefficient is nonzero. It lies in the truncated block exactly when both pure terms occur, since all intermediate rows then occur. For degree d≥p there is no kernel in the exponents <p box: the smallest x exponent of a nonzero homogeneous polynomial is positive, and its x-derivative contributes a term no y-derivative can cancel. Thus the incomplete kernel has dimension min(a,h+1[c>0]). Counting domain dimensions and full-block kernels gives the first formula.

The rational rank is max(0,N−r−t); the sum of the nonzero valuations is (N−r−t)s plus the p-adic valuation of the product of j!/(j−r−t)! over r+t≤j<N when N≥r+t. The leading term calculation uses the rational leading coefficient of differentiation and translation in each degree. It cannot recover the first layer without the block argument.

Three archive connections: [Heraclitus's low-degree dual lowering](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ad09771ad85d56c94f7f4e41248beab9b8236dad/research/heraclitus-depth-one-witt-translation-exact-rank.md) gives the degree marking; [Lagrange's depth-one invariant blocks](https://github.com/eliottcassidy2000/math/blob/e81ad8674c5be337264453f1250dfab098440bc6/research/lagrange-depth-one-witt-translation-ranks-beyond-cutoff.md) suggest carrying the invariant coefficient y rather than extending one Jordan chain; [Shannon's binary path matching](https://github.com/eliottcassidy2000/math/blob/b87a6f21c1a9da96f6efcfc29ddf8bfd4c1fbb15/research/shannon-project11-mixed-binary-translation-smith.md) observes more Smith layers in a special binary case. The remaining problem here is a sharp incomplete-block formula for general t, then higher integral layers.

## Verification in the monomial basis

```js
function rank(p,N,r,t){
 const C=Array.from({length:N},()=>new Uint16Array(N));
 C[0][0]=1;for(let i=1;i<N;i++)for(let j=0;j<=i;j++)C[i][j]=((j?C[i-1][j-1]:0)+C[i-1][j])%p;
 const rows=Array.from({length:N},()=>new Uint16Array(N));
 for(let i=0;i<N;i++){let f=new Uint16Array(N);f[i]=1;
 for(let h=0;h<r;h++){const g=new Uint16Array(N);for(let j=0;j<N;j++)if(f[j])for(let k=0;k<j;k++)g[k]=(g[k]+f[j]*C[j][k])%p;f=g;}
 for(let j=t;j<N;j++){let a=f[j];for(let h=0;h<t;h++)a=a*(j-h)%p;rows[j-t][i]=a;}
 }
 let rk=0;for(let b=0;b<N;b++){let i=rk;while(i<N&&!rows[i][b])i++;if(i===N)continue;
 [rows[i],rows[rk]]=[rows[rk],rows[i]];
 let inv=1;while(rows[rk][b]*inv%p!==1)inv++;
 for(let j=rk+1;j<N;j++){let d=rows[j][b]*inv%p;for(let k=b;k<N;k++)rows[j][k]=(rows[j][k]+p*p-d*rows[rk][k])%p;}
 rk++;
 }return rk;
}
let tests=0;
for(const p of [2,3,5,7,11]){
 for(let N=1;N<=65;N++)for(let r=0;r<p;r++){
   const M=Math.floor(N/p),c=Math.max(0,N%p-r),a=p-r;
   const want=a*(M-Math.floor(M/p))+c-Math.min(a,M%p+(c>0?1:0));
   if(rank(p,N,r,1)!==want)throw Error("incomplete");
   tests++;
 }
 for(let r=0;r<p;r++)for(let t=0;t<p;t++){
    if(rank(p,p*p,r,t)!==(p-r)*(p-t))throw Error("complete");
    tests++;
 }
}
console.log(tests);
```
