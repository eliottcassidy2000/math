# Fixed orientation twists at distance two: a sibling matching and two exceptional magnitudes

[Shannon's rank-one theorem for −123](https://github.com/eliottcassidy2000/math/blob/bb60f6b3f065eca93eb29fdae4b1b5d81b0e14ef/research/berggren-minus-123-orientation-exact-rank-one.md) gives infinitely many retained Berggren vertices but no inherited parent–child edge, by [Weil's shared-edge resultant](https://github.com/eliottcassidy2000/math/blob/6d1dc270de41e46a8d4f2a75f0dd61491f332ab8/research/weil-berggren-shared-twist-edge-and-periodic-gilbreath-discriminants.md). If instead one joins two retained vertices whose distance in the full tree is at most two, their graph can be determined exactly at −123. In fact the same graph description holds for **every globally represented twist −D except possibly D=3 or 8643**.

## The matching

Use the positive parameter t=m/n>1, with opposite-parity primitive coordinates, and child maps
```
L(X,Y)=(X+2Y,Y),     M(X,Y)=(2X+Y,X),     R(X,Y)=(2X−Y,X).
```
A vertex is retained when Q(m,n)/D is a rational square. The three child intervals are L=(3,∞), M=(2,3), R=(1,2), and every nonroot vertex has a unique parent. There are no t=2 or t=3 vertices on a D other than 3: their Q squarefree part equals 3. Weil's identities give exactly equal outside-child quartic values, and equivalent reads in two distinct one-step types require D=3. Thus for any D≠3 a middle child has no retained sibling, and an outside child has the other outside child as its unique retained sibling. It is sent to that sibling by t↦(2t−5)/(t−2), the [Klein involution B](undefined). Its determinant is one and it preserves the opposite-parity condition. Example: t=4 and t=3/2, both on −123, are siblings from t=2; Q(4,1)=Q(3,2)=123. They are isolated in the induced tree, but paired at distance two.

The only other possible distance-two pairs are grandparent–grandchild pairs. If a prime divides D, the two homogeneous quartic values must both vanish modulo it; primitivity and the unimodular maps allow the [homogeneous Sylvester resultant](https://www.cs.cornell.edu/kozen/Papers/resultant.pdf) as a common-root test.

## Complete two-step resultant screen

Abbreviate L and R by O when only the category matters. The absolute resultants Res(Q,Q∘second∘first) are:

| first | second | resultant |
|---|---|---|
| O | O | 2²⁵·3⁵·43·67 |
| O | M | 2²⁰·3⁶·7² |
| M | O | 2²⁰·3⁸·409² |
| M | M | 2²⁶·3⁴·13² |

The nine exact determinant factors are replayed below. Intersect these supports with the [mod-40 local twist law](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md), including D≡3 or 27 mod40. Candidate D values are respectively {3,43,67,8643}, {3}, {3,1227}, {3}. A direct projective mod-7 square test excludes 43 and 67 in every outside-outside word and 1227 in both middle-outside words: in each case no point in P¹(F₇) has both DQ values square (zero is allowed in this necessary screen). This leaves only **3 and 8643=3·43·67** as possible twist magnitudes for any grandparent–grandchild pair. These are necessary candidates, not a claim that either occurs. An exact finite search through parent numerator 512 in both candidates found no such pair.

Consequently at −123 (and every globally represented twist off the exceptional list) the distance-at-most-two graph has precisely isolated middle vertices and outside sibling edges. The two categories are infinite at −123, by its rank one and [density of each positive parent interval](undefined). In the common fixed-twist height limit their respective vertex shares are the normalized masses of (2,3) and (1,2)∪(3,∞) against dt/√Q(t), restricted to t>1. This uses [the established real-height law](https://github.com/eliottcassidy2000/abstract-structures/blob/c0b03fac5b16b15239a4e6c2d801821be4700ae7/abstract-concepts/berggren-orientation-one-rational-witness-gives-dense-parents.md), not a uniform assumption on tree depth. B changes logarithmic parameter height by O(1), so it does not change the leading count; at a finite cutoff one member of a sibling pair can still be out of range.

## Resultant and finite check

```js
function resultantData(){
 const T=[[1n,2n,0n,1n],[2n,1n,1n,0n],[2n,-1n,1n,0n]], Q=[3n,-16n,30n,-32n,27n];
 const mult=(m,n)=>[m[0]*n[0]+m[1]*n[2],m[0]*n[1]+m[1]*n[3],m[2]*n[0]+m[3]*n[2],m[2]*n[1]+m[3]*n[3]];
 function form([a,b,c,d]){
  const row=Array(5).fill(0n);
  for(let k=0;k<5;k++){
   let w=[1n];for(let r=0;r<4;r++){
    const [u,v]=r<4-k?[a,b]:[c,d];
    const z=Array(w.length+1).fill(0n);for(let j=0;j<w.length;j++){z[j]+=u*w[j];z[j+1]+=v*w[j];}
    w=z;
   }
   for(let j=0;j<5;j++)row[j]+=Q[k]*w[j];
  }return row;
 }
 function res(a,b){
  const M=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>(i<4?a:b)[j-i%4]??0n));
  let prev=1n,sgn=1n;for(let u=0;u<7;u++){
   let k=u;while(k<8&&M[k][u]===0n)k++;if(k===8)return 0n;
   if(k!==u){[M[u],M[k]]=[M[k],M[u]];sgn=-sgn;}
   const d=M[u][u];for(let i=u+1;i<8;i++)for(let j=u+1;j<8;j++){const t=M[i][j]*d-M[i][u]*M[u][j];if(t%prev!==0n)throw 'bad Bareiss division';M[i][j]=t/prev;}
   for(let i=u+1;i<8;i++)M[i][u]=0n;prev=d;
  }return sgn*M[7][7];
 }
 function fac(z){if(z===0n)return 'zero';if(z<0n)z=-z;const out={};for(let p=2n;p*p<=z;p++)if(z%p===0n){let e=0;do{z/=p;e++;}while(z%p===0n);out[String(p)]=e;}if(z>1n)out[String(z)]=1;return out;}
 return T.flatMap((m,i)=>T.map((n,j)=>[i,j,fac(res(Q,form(mult(n,m))))]));
}
console.log(resultantData());
```
```js
const mod=(x,p)=>(x%p+p)%p;
const T=[([x,y])=>[x+2*y,y],([x,y])=>[2*x+y,x],([x,y])=>[2*x-y,x]];
const Q=([x,y])=>3*x**4-16*x**3*y+30*x*x*y*y-32*x*y**3+27*y**4;
const F7=[...Array.from({length:7},(_,x)=>[x,1]),[1,0]];
for(const [i,j,D] of [[0,0,43],[0,2,43],[2,0,43],[2,2,43],[0,0,67],[0,2,67],[2,0,67],[2,2,67],[1,0,1227],[1,2,1227]]) {
 const sq=v=>[0,1,2,4].includes(mod(D*Q(v),7));
 if(F7.some(v=>sq(v)&&sq(T[j](T[i](v)))))throw [i,j,D];
}
function brute(B=1500){
const F=(x,y)=>3n*x**4n-16n*x**3n*y+30n*x*x*y*y-32n*x*y**3n+27n*y**4n;
const L=([m,n])=>[m+2n*n,n], M=([m,n])=>[2n*m+n,m], R=([m,n])=>[2n*m-n,m], moves=[L,M,R];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function sq(x){if(x<2n)return true; if(![0n,1n,4n,9n].includes(x%16n))return false;let a=1n<<BigInt((x.toString(2).length+1)>>1);for(;;){let b=(a+x/a)>>1n;if(b>=a)return a*a===x;a=b;}}
const out=[];
for(let m=2n;m<=BigInt(B);m++)for(let n=1n;n<m;n++)if((m+n)&1n){
 const f=F(m,n);
 for(let D of [3n,8643n])if(f%D===0n&&sq(f/D)&&gcd(m,n)===1n){
  const kids=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++){const v=moves[j](moves[i]([m,n]));const h=F(...v);if(h%D===0n&&sq(h/D))kids.push([i,j,v.map(String)]);}
  if(kids.length)out.push([String(D),String(m),String(n),kids]);
 }
}
return out;
}
if(brute(512).length)throw 'a second-level inherited pair was found';
```
