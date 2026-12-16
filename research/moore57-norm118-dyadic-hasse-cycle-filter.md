# A second local filter on the norm-118 deficiency cycles

Of the 14,647 norm-118 deficiency lists of odd length, 7,557 give a Gram rationally isometric to the identity over Q₂. Of the 7,328 passing [the Q₅ test](https://github.com/eliottcassidy2000/math/blob/9681531d8621adacbf061e5fd730244015df3842/research/moore57-norm118-complete-rational-five-adic-cycle-test.md), just **3,809** pass at both primes. A concrete five-adically admissible list eliminated at two is (3,4,52).

Put C_l=7I−A(C_l). The all-ones border gives
```
G ⊥ <-1> ≅ (⊥ C_l) ⊥ <-64/5>.
```
The final one-dimensional coefficient has squareclass −320. Write p₀=1,p₁=7,p_j=7p_(j−1)−p_(j−2). For j<l the leading principal j-minor is the path determinant p_j. The full cyclic determinant is p_l−p_(l−2)−2 (by adding the end edge in the determinant expansion; its quadratic term contributes −p_(l−2), and the two new oriented cycle permutations contribute −2). Thus the rational diagonal for C_l is
```
p₁/p₀, p₂/p₁, …, p_(l−1)/p_(l−2), (p_l−p_(l−2)−2)/p_(l−1).
```
The code multiplies their determinant squareclasses and Hilbert-symbol pairs using the explicit dyadic formula and the dimension/determinant/Hasse classification from [Serre, A Course in Arithmetic](https://link.springer.com/book/10.1007/978-1-4684-9884-4), chapters III–IV. Every surviving odd-cycle list has the same bordered determinant squareclass as the bordered identity. Its Hasse bit is zero exactly when it is rationally isometric; cancel the common −1 line. This does not establish integral equivalence, an incidence root, or graph existence.

```js
function census(){
const p=[1n,7n];for(let i=2;i<=59;i++)p.push(7n*p[i-1]-p[i-2]);
const mod8=x=>Number((x%8n+8n)%8n);
function tag(a){let v=0;while(a%2n===0n){a/=2n;v^=1;}return [v,mod8(a)];}
const mul=(a,b)=>[a[0]^b[0],a[1]*b[1]%8];
function hil(a,b){const [x,u]=a,[y,v]=b;return (((u-1)*(v-1)/4+x*(v*v-1)/8+y*(u*u-1)/8)%2+2)%2;}
const append=(r,t)=>[mul(r[0],t),r[1]^hil(r[0],t)]; const blocks={};
for(let l=3;l<=59;l++){
const d=p[l]-p[l-2]-2n;
let z=[[0,1],0];for(let i=1;i<l;i++)z=append(z,mul(tag(p[i]),tag(p[i-1])));z=append(z,mul(tag(d),tag(p[l-1])));blocks[l]=z;
}
const n=[0,0,0,0],types=[],bad=[];function scan(left,min,c,u,r,w){
if(!left){if(!(c%2))return;n[0]++;let s=append(r,tag(-320n));if(s[0].join()!=tag(-1n).join())throw Error("det");const sq5=u===1||u===4;if(sq5)n[1]++;if(s[1]===0)n[2]++;else if(bad.length<10)bad.push(w);if(sq5&&s[1]===0)n[3]++;return;}
for(let l=min;l<=left;l++){let u5=l;while(u5%5===0)u5/=5;let d=blocks[l];scan(left-l,l,c+1,u*u5%5,[mul(r[0],d[0]),r[1]^d[1]^hil(r[0],d[0])],[...w,l]);}
}scan(59,3,0,1,[[0,1],0],[]);return {n,bad,blocks};
}
const r=census();
if(String(r.n)!=="14647,7328,7557,3809")throw Error("bad census");
```
