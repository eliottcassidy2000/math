# Equality and the next gap in normalized Pascal Hamming work

Use the normalized dyadic Hamming work W and four-rail recursion from [the switch valuation theorem](https://github.com/eliottcassidy2000/math/blob/e0d07ab7d54bbbcd884f38d9a74421beccfcf058/research/gilbreath-switch-valuation-pointwise-optimum-and-cover-growth.md). The values immediately above 1 are exactly **4/3, then 13/9**. Equality at 4/3 holds precisely for
```
X^a (1+X)^v (1+X^(2^s)+X^(2^(s+1))).
```
This is for Hamming work, not static vertex-cover work or an infinite prime-height bound.

Write the cluster as D^v b with b of odd weight and remove translations and any repeated dyadic dilation from b. Those operations leave W unchanged, as in the linked recursion. A nonmonomial reduced b has both parity rails f,g, one of odd weight and one of even weight. The four nonzero terms in
```
3W(b)=W(f)+W(g)+W(f+g)+W(f+Xg)
```
are at least one. The equality case W=1 consists exactly of translated pure derivatives: a noncanonical reduced b already has W≥4/3. Hence equality at 4/3 requires all four terms to be translated pure derivatives. Every odd-weight one must be a monomial. If f is the odd rail X^a, then both binomial cancellations f+g and f+Xg are monomials, so supp g={a−1,a}. This gives three consecutive sites in b. If g is the odd rail X^a, then supp f={a,a+1}, with the same result. Conversely three consecutive sites have all four terms canonical. Undoing the stripped operations gives exactly the stated family (dilating D^v only changes its power).

Outside those two classes at least one of the four pieces has W≥4/3. Thus W≥(3+4/3)/3=13/9. The cluster 1+X+X³ realizes it: its rails are 1 and 1+X, and the two sums are X and 1+X+X². That proves no limiting values intervene. The interpretation for Gilbreath is exact: removing the maximal common Pascal difference and a common dyadic spacing leaves a smallest nontrivial same-family defect, the three consecutive pulses. This measures algebraic workload after the cap-three premise has been supplied.

## Finite replay
~~~js
function D(a){return a.slice(1).map((x,i)=>x^a[i]);}
function C(a){let z=0;for(let j=0;j<a.length;){if(!a[j]){j++;continue;}let k=j+1;while(k<a.length&&a[k])k++;z+=Math.ceil((k-j)/2);j=k;}return z;}
function cost(a,T){let z=0;for(let t=0;t<T;t++){z+=C(a);a=D(a);}return z;}
function W(a,T){let s=0;for(let j=0;j<T;j++){s+=a.reduce((r,x)=>r+x,0);a=D(a);}return s}
function trim(n){while(n&&!(n&1))n>>=1;return n}
function strip(n){while(!(n.toString(2).split('1').length%2===0)){let p=0,k=0;while(n){p^=n&1;n>>=1;k=(k<<1)|p;}let z=0;while(k){z=(z<<1)|(k&1);k>>=1;}n=trim(z);}return n;}
let checked=0;
for(let n=1;n<512;n++){let a=Array.from({length:9},(_,i)=>(n>>i)&1),X=[...Array(64).fill(0),...a,...Array(64).fill(0)];let d=W(X,64)-W(X,32);if(![486,648].includes(d)&&d<702)throw Error(n);
let h=strip(trim(n)), tri=false;for(let e=1;e<=8;e*=2)if(h===(1|(1<<e)|(1<<(2*e))))tri=true;if((d===648)!==tri)throw Error([n,h,d]);checked++}
console.log({checked});
~~~
