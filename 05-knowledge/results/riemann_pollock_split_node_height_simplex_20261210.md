# Integer height puts a sharp shared budget on split Pollock nodes

For the octahedral–icosahedral pair put
\[
 O(x)=(2x^3+x)/3,\qquad I(y)=(5y^3-5y^2+2y)/2 .
\]
Let \(\delta_p(n)=\lim_{k\to\infty}p^{-k}\#\{x,y\bmod p^k:O(x)+I(y)\equiv n\bmod p^k\}\). At 29 the [local split-node calculation](https://github.com/eliottcassidy2000/math/commit/35b0cdb196cbf8c54410c7430b28028cf4445eb2) proves the local factor is unbounded. The new point is that an integer target cannot buy the maximal digit depth separately at each prime.

**Theorem.** Let \(S\) be any fixed nonempty finite set of primes \(p>5\) having at least one split node for this pair, and write \(s=|S|\). Then
\[
       \max_{1\le n\le X}\ \prod_{p\in S}\delta_p(n)
       \ \sim\ \frac{\prod_{p\in S}(1-1/p)}
                         {s^s\prod_{p\in S}\log p}
                   (\log X)^s .                                  \tag{1}
\]
More precisely, the limiting normalized depth profiles of positive integers at those primes are exactly the simplex \(\{(x_p):x_p\ge0,\ \sum x_p\le1\}\). For \(S=\{29\}\), (1) is \( (28/29)\log_{29} X\). For \(S=\{7,29\}\), it is \( (6/7)(28/29)(\log X)^2/[4\log 7\log 29]\), not the product of the two separate maxima. This is a fixed finite product, not an estimate for the infinite singular series or the number of integer representations.

## 1. Only split critical branches can purchase unbounded depth

In depressed coordinates the critical points are at \((\pm\alpha,\pm\beta)\), with \(\alpha^2=-1/6,\ \beta^2=-1/45\), and the critical values are
\[
                       \frac4{27}+\frac{\pm2\alpha\pm\beta}{9}.
\]
They are pairwise distinct in characteristic zero and all irrational: in a complex embedding the two imaginary magnitudes \(|2\alpha|\) and \(|\beta|\) differ. Thus an integer target never equals an exact critical value. For \(p>5\), all critical points that are rational mod \(p\) have unique Hensel lifts. The split test at an oriented node is that \(-15\alpha\beta\) be a square with the appropriate signs of \(\alpha,\beta\). For example \((\alpha,\beta)=(1,3)\bmod7\) and \((13,3)\bmod29\) are split. At other primes the [node and tangent census](https://github.com/eliottcassidy2000/math/commit/a947b84fef99689473d44bea1f9c3147f12a22af) distinguishes rational nodes from rational tangent branches.

In a singular ball of radius \(p^{-1}\) the two one-variable Taylor expansions have nonzero quadratic coefficients. The cubic remainders are absorbed by changes \(z\mapsto z\sqrt{1+p u z}\) with \(u\) an integral unit, which preserve the measure of the ball. The quadratic form is either a split product in two variables or an unramified quadratic norm. At a split node of critical value \(\gamma\in\mathbb Z_p\), the contribution for a target with \(k=v_p(n-\gamma)\ge2\) is \((1-1/p)(k-1)\), by counting the possible valuation of the first factor after dividing out \(p^2\). Norm nodes have bounded contributions (zero at odd depth and \(1+1/p\) at positive even depth); smooth residue classes give bounded contributions as well. These are exactly the two behaviors in the [split seam](https://github.com/eliottcassidy2000/math/commit/35b0cdb196cbf8c54410c7430b28028cf4445eb2) and [norm law](https://github.com/eliottcassidy2000/math/commit/95e78cc696b77540aac5582d0086b6d1600e7622).

Let \(b_p(n)=\max_\gamma v_p(n-\gamma)\) over split critical values at \(p\). Pairwise distinctness bounds the second-largest valuation independently of \(n\), even if two values have the same first digit (as at 29). Consequently, uniformly for integer \(n\),
\[
                   \delta_p(n)=(1-1/p)b_p(n)+O_p(1).             \tag{2}
\]

## 2. All the primes spend one height budget

Fix one split value \(\gamma_p\) at each \(p\in S\). Apply the [p-adic Subspace Theorem of Schlickewei](https://www.sciencedirect.com/science/article/pii/0022314X77900737) to \((n,1)\): at the real place take \(X,Y\), and at \(p\) take \(X-\gamma_pY,Y\). These are independent at every place. The product of their absolute values is
\[
                         n\prod_{p\in S}|n-\gamma_p|_p .
\]
If \(\sum_{p}v_p(n-\gamma_p)\log p>(1+\varepsilon)\log n\), this product is \(<n^{-\varepsilon}\). The resulting integer pairs lie in finitely many proper linear subspaces, each containing at most one pair of the form \((n,1)\). There are only finitely many choices of critical branches across \(S\). Thus, for every \(\varepsilon>0\) and all sufficiently large \(n\),
\[
                         \sum_{p\in S} b_p(n)\log p
                                    \le(1+\varepsilon)\log n.    \tag{3}
\]
The threshold is ineffective here. An elementary norm estimate from the quartic critical polynomial would instead give a larger total budget.

Conversely fix any nonnegative \(x_p\) with sum \(\le1\). At each positive \(x_p\), choose one split node and prescribe \(n\) to match it to exactly \(k_p\) digits; take \(k_p=\lfloor x_p(\log X-C)/\log p\rfloor\) and then require a different next digit. Eventually this branch's depth is larger than the separations from every other branch. If \(x_p=0\), choose a residue differing from every split critical value modulo \(p\) (at most four are forbidden and \(p>5\)). The joint modulus is \(\prod_p p^{k_p+1}\le X/4\) for fixed \(C\) sufficiently large, e.g. \(C>\log(4\prod_p p)\). CRT supplies a positive integer representative in \([X/2,X]\). On these integers \(b_p(n)\log p/\log n\to x_p\). Together with (3) this proves the full simplex statement. For critical values whose residue classes collide, it is the **chosen exact critical branch** that is matched digit by digit, not the common residual fiber.

Finally (2) shows that the normalized product in (1) is maximized on this simplex by \(x_p=1/s\), from arithmetic–geometric mean. More formally, upper-bound each \(\delta_p\log p/(1-1/p)\) by \(b_p(n)\log p+O_p(1)\), apply AM–GM with (3), and let \(\varepsilon\to0\); finitely many small \(n\) do not affect the leading order. The balanced CRT profile gives the matching lower bound for all sufficiently large \(X\). This is a quantitative local-to-global restriction on the **addresses of the target**, not a representation of that target as a sum of polygonal or Platonic numbers.

## 3. A finite two-prime control

Choose the oriented split roots \((1,3)\bmod7\), \((13,3)\bmod29\). Matching their targets at depths exactly 5 and 3 respectively gives, for example, \(n=5\,958\,994\,470\), with residues \(72620\bmod 7^6\) and \(152045\bmod29^4\). The code below uses exact modular Hensel and CRT checks and counts both finite local histograms. The results are \(504210/117649=30/7\) and \(2707179/707281=111/29\), respectively. This simply checks the finite construction and normalizations.

```js
const mod=(a,m)=>(a%m+m)%m;
function inv(a,m){let b=m,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("inverse");return mod(u,m);}
function root(p,A,w,k){let m=p;for(let j=1;j<k;j++){const m2=m*p;let ok=false;for(let t=0n;t<p;t++){const z=w+t*m;if(mod(A*z*z+1n,m2)===0n){w=z;ok=true;break;}}if(!ok)throw Error("lift");m=m2;}return w;}
function target(p,a,b,k){const m=p**BigInt(k);a=root(p,6n,a,k);b=root(p,45n,b,k);return mod(4n*inv(27n,m)+(2n*a+b)*inv(9n,m),m);}
function val(p,x){let j=0;while(x%p===0n){j++;x/=p;}return j;}
function sample(){
 const k7=5,k29=3,m7=7n**BigInt(k7+1),m29=29n**BigInt(k29+1);
 const a=target(7n,1n,3n,k7+1),b=target(29n,13n,3n,k29+1);
 const A=mod(a+7n**BigInt(k7),m7),B=mod(b+29n**BigInt(k29),m29);
 const n=A + m7*mod((B-A)*inv(m7,m29),m29);
 if(val(7n,n-a)!==k7||val(29n,n-b)!==k29)throw Error("incorrect profile");
 return [n,A,B,a,b,m7*m29].map(String);
}
function check(){
 const n=BigInt(sample()[0]);const out=[];
 for(const [p,k] of [[7,6],[29,4]]){
  const m=p**k, M=BigInt(m), norm=x=>(x%m+m)%m;
  const oi=Number(inv(3n,M)),ii=Number(inv(2n,M));
  const oa=new Uint32Array(m),ib=new Uint32Array(m);
  const o=x=>norm(norm(2*norm(x*x)+1)*x), c=x=>norm(norm(norm(5*x-5)*x+2)*x);
  for(let x=0;x<m;x++){oa[norm(oi*o(x))]++;ib[norm(ii*c(x))]++;}
  let n0=Number(n%M),num=0;for(let t=0;t<m;t++)num+=oa[t]*ib[norm(n0-t)];
  out.push([p,k,n0,num,m,num/m]);
 }
 return out;
}
console.log(sample(),check());
```
