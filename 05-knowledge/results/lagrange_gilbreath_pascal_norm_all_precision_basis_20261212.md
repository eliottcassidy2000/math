# Complete valuation basis for dilated Pascal comparisons

The binary weights 1, 4, 10 in [Weil's third carry](https://github.com/eliottcassidy2000/math/commit/bc502f1f7a3fddc557ec6fac97fca04003fb373c) are the start of an exact cyclotomic basis at **every prime and every precision**. For a nonzero integer polynomial P(Z,Y) of Y-degree n, the coefficient valuation of P(x^(p^d),(1+x)^(p^d)) is constant as soon as p^d>n. If the coefficient content of P has valuation c, this stabilized valuation is at most

    c + n + 2 v_p(n!),

and the bound is attained at every n. In particular the requisite dilation depth is logarithmic in the smaller variable degree (interchange variables as below), not linear. These are valuations of the linear Pascal read, not a result about actual prime-gap differences.

## Norm stages and their leading residues

Let F_b(Z,Y) be the monic, degree-p^b norm

    F_b(u^(p^b),Y) = product_(zeta in mu_(p^b))
                       [Y−(1+zeta*u)^(p^b)].

Its coefficients are integers in Z: invariance under multiplying u by a p^b-th root gives only powers of u^(p^b), while cyclotomic Galois invariance makes the algebraic integer coefficients rational. In particular F_0=Y−1−Z and F_1 at p=2 is (Y−1−Z)^2−4Z. Let d>b and put C=(1+x)^(p^(d−b)), V=x^(p^(d−b)). The read of F_b factors, after refining the difference of p^b-th powers, as

    product_(eta,xi in mu_(p^b)) [C−eta−xi V].

Here xi=eta*zeta is an independent index. Use the coefficient Gauss valuation in the cyclotomic splitting field, normalized by v(p)=1; its additivity follows by reducing normalized polynomials into a polynomial ring over the residue field. In a factor, the constant coefficient 1−eta and the top coefficient 1−xi cannot cancel with the interior. The interior minimum is 1, since v_p binom(p^r,j)=r−v_p(j) for 0<j<p^r. Thus its valuation is min(1,v(1−eta),v(1−xi)). A root of exact order p^k has v(1−eta)=1/(p^(k−1)(p−1)), from the Eisenstein translated cyclotomic polynomial. The number of pairs of maximum order exactly p^k is p^(2k)−p^(2k−2). Summing yields

    w_b = 1+(p+1)(p^b−1)/(p−1) = p^b+2 v_p((p^b)!).

Let U=x^(p^(d−b−1)), so V=U^p. The normalized leading residue of each factor of valuation below one is a nonzero polynomial in V, up to a field unit. For odd p the only factor of valuation one is eta=xi=1; its divided interior is a nonconstant polynomial in U of degree p−1 with nonzero derivative. The same holds for b=0 at p=2 (interior U). For p=2 and b>=1 the four pairs eta,xi in {1,−1} instead contribute product

    U (U+1) (U+U²) (U+1+U²) = U^6+U^5+U^3+U²,

again with nonzero derivative. All other factors contribute polynomials in U^p. Therefore the normalized leading residue of F_b belongs to F_p(U) but not to F_p(U^p). Normalizing each factor by its cyclotomic uniformizer rather than by a rational p-power can only multiply this product by a nonzero scalar; the total weight w_b is integral and the norm has integer coefficients.

## Full valuation formula

Write k=sum k_b p^b in base p and B_k=product F_b^(k_b). Each B_k is monic of Y-degree k, so these products form an integral triangular change of basis over Z[Z]. For d fixed, reduce P by the monic F_d if necessary: F_d vanishes identically under the d-th read. Write the remainder as sum_(0<=k<p^d) A_k(Z) B_k(Z,Y). At each b, the residue just proved generates the degree-p purely inseparable extension F_p(U)/F_p(U^p). Its powers 0 through p−1 give a basis of that step. Hence the normalized residues of B_k form a basis over F_p(x^(p^d)) of F_p(x), by successive extension. No coefficients in that lower field can cancel a minimum-weight term. The exact valuation at any precision is consequently

    min_k [ v_p(A_k) + W(k) ],       W(k)=sum k_b w_b = k+2 v_p(k!),

with coefficientwise valuations and the zero remainder assigned infinity. The last equality is Legendre's formula using the base-p digit sum. This formula is independent of d once p^d>deg_Y P, since the basis expansion then no longer requires reduction. The primitive content of at least one A_k is exactly that of P by the invertible integral basis change. As W(k) increases with k, the upper bound is c+W(n), attained by p^c B_n. To use the smaller variable degree, replace x by −1−x: it interchanges the two entries up to multiplying both by (−1)^(p^d), without changing the coefficient valuation (the change in x is unimodular). One may fix this sign across positive d, so the same stability result applies.

In the binary case the next weights after 1,4,10 are 22,46,94. The first new weight w_b detects the exact relation from scale p^b when it is read at any larger scale.

## Exact replay

The cyclotomic integer replay checks valuation and the required residue support for 39 diagonally zero or nonzero norm stages, across p=2,3,5,7.

```js
function choose(n){
 const b=[1n];for(let k=1;k<=n;k++)b.push(b[k-1]*BigInt(n+1-k)/BigInt(k));return b;
}
function read(p,d,b) {
 const q=p**d,a=p**b,h=q/a,B=choose(q),C=choose(a);
 if(!b){B[0]=B[q]=0n;return B;}
 const s=a/p,store=new Map([[0,1n]]);
 function add(M,key,x){if(x)M.set(key,(M.get(key)??0n)+x);}
 for(let j=0;j<a;j++){
  const terms=[];
  for(let k=0;k<=q;k++)terms.push([k,0,B[k]]);
  for(let k=0;k<=a;k++)terms.push([h*k,(j*k)%a,-C[k]]);
  const next=new Map();
  for(const [key,v] of store)if(v)for(const [e,z,c] of terms){
   const power=Math.floor(key/a)+e;
   let w=(key%a+z)%a;
   if(w<(p-1)*s)add(next,power*a+w,v*c);
   else {w%=s;for(let i=0;i<p-1;i++)add(next,power*a+w+i*s,-v*c);}
  }
  store.clear();for(const [k,v] of next)if(v)store.set(k,v);
 }
 const out=Array(q*a+1).fill(0n);
 for(const [k,v] of store){if(k%a)throw Error("nonintegral norm");out[k/a]=v;}
 return out;
}
function v(x,p){if(!x)return Infinity;const q=BigInt(p);let w=0;while(x%q===0n){x/=q;w++;}return w;}
let checks=0;
for(const [p,maxd] of [[2,5],[3,3],[5,2],[7,2]])for(let d=1;d<=maxd;d++)for(let b=0;b<=d;b++){
 const a=read(p,d,b),w=Math.min(...a.map(x=>v(x,p)));
 if(b===d){if(w!==Infinity)throw Error("diagonal");}
 else {
  if(w!==1+(p+1)*(p**b-1)/(p-1))throw Error([p,d,b,w]);
  const h=p**(d-b-1),live=a.flatMap((x,i)=>v(x,p)===w?[i]:[]);
  if(!live.every(i=>i%h===0)||live.every(i=>i%(h*p)===0))throw Error("residue");
 }
 checks++;
}
console.log(checks);
```
