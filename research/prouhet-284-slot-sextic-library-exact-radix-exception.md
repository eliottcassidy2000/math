# A 284-slot sextic library with exactly two bad radix classes

At the sharp 142-mark budget, the [universal Chernick construction](https://github.com/eliottcassidy2000/abstract-structures/blob/feedaa5f245c60ddfaec73f988701099f723b1a4/abstract-concepts/prouhet-sixth-moment-326-slots-frobenius-obstructions.md) uses 326 shared slots. Allowing two exceptional classes modulo 59 gives a **284-slot** construction. Its failure is exactly one factor of 59, with no higher-power failure.

Use the 14-mark Gloden polynomial P from [the earlier packing certificate](https://github.com/eliottcassidy2000/math/blob/89c525c7b44947cec03a343f7e281882032c65a1/research/prouhet-sextic-142-mark-universal-library.md) and put Q=P/(1−z)^7. The 128-mark switch uses (1,23,29,31,43,47,109); its subset sums are distinct with maximum 283. The cyclotomic norms of Q in orders 23,29,31,43,47,109 are respectively

    1, 59², 61², 1, 563², 185509061².

At 31,47,109 those norm primes are −1 modulo their orders, and so cannot cause an integer-radix gcd. At 29 the gcd modulo 59 is z²+45z+1=(z−22)(z−51). Thus only b≡22,51 mod 59 can fail.

**Exact precision.** Multiplication by Q on ℤₚ[z]/Φ_s has mod-p nullity equal to the residue gcd degree. This counts its positive Smith valuations, whose sum is the norm valuation. At (s,p)=(29,59) both are two, so the local Smith exponents are (1,1) and p belongs to (Q,Φ_s) over ℤₚ. The normalized integer gcd is therefore exactly 59 in those two classes (density 2/59), and exactly 1 everywhere else.

At (53,23), the norm valuation and nullity are both 4. The exact gcd modulo 23 is z⁴+10z³+20z²+10z+1. Its four roots are visible over F_(23^4), but **none** lifts as a simultaneous root modulo 23² over an unramified extension. The same argument applies whenever the norm valuation equals the first nonzero residue degree: there is exactly one common Frobenius orbit and no simultaneous second-digit lift. Extension-field degree and adic precision are distinct here. This is not a prime-weighted estimate.

## Replay

The loop up to 500 is only a spot check; the norm and Smith argument give the all-radix claim.

```js
const A=[-50,-38,-13,-7,24,33,51], S=[1,23,41,43,47,53,139], D=[1,23,31,41,47,103,107];
const P=Array(103).fill(0n); for(const a of A){P[51+a]++;P[51-a]--;}
function ok(b){if(!b)throw Error("certificate failed");}
for(let k=0;k<=6;k++)
  ok(A.reduce((v,a)=>v+BigInt(51+a)**BigInt(k)-BigInt(51-a)**BigInt(k),0n)===0n);
let R=P;
for(let i=0;i<7;i++){
  let c=0n; const Q=R.slice(0,-1).map(v=>c+=v);
  ok(c+R.at(-1)===0n); R=Q;
}
function det(M){
  let last=1n, sign=1n, n=M.length;
  for(let j=0;j<n-1;j++){
    let k=j;while(k<n&&!M[k][j])k++;if(k===n)return 0n;
    if(k!==j){[M[j],M[k]]=[M[k],M[j]];sign=-sign;}
    let t=M[j][j];
    for(let a=j+1;a<n;a++){
      for(let b=j+1;b<n;b++){
        let z=t*M[a][b]-M[a][j]*M[j][b];ok(z%last===0n);M[a][b]=z/last;
      }
      M[a][j]=0n;
    }
    last=t;
  }
  return sign*M[n-1][n-1];
}
function norm(q){
  let v=Array(q).fill(0n);R.forEach((a,i)=>v[i%q]+=a);
  return det(Array.from({length:q-1},(_,i)=>Array.from({length:q-1},(_,j)=>
    v[(q+i-j)%q]-v[(2*q-1-j)%q])));
}
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
for(const [q,p,e] of [[23,1,1],[41,409,2],[43,1,1],[47,563,2],[53,23,4],[139,22467568297,2],[31,61,2],[103,7454933,2],[107,166295119,2],[109,185509061,2]]) {
  ok(prime(q)&&norm(q)===BigInt(p)**BigInt(e));
  if(p>1)ok(prime(p)&&p!==q&&p%q!==1);
}
function support(L){let out=[0];for(const s of L)out.push(...out.map(t=>t+s));ok(out.length===128&&new Set(out).size===128);return new Set(out);}
ok(Math.max(...support(S))===347);
const T=support(D);ok(Math.max(...T)===353);
ok(P.every((v,i)=>!v||!T.has(i+259)));
for(let j=0;j<259;j++)ok(P.some((v,i)=>v&&T.has(i+j)));
function evalpoly(r,b){let x=0n;for(let i=r.length-1;i>=0;i--)x=x*b+r[i];return x;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
const E=[1,23,29,31,43,47,109];ok(Math.max(...support(E))===283);
for(let b=2n;b<=500n;b++){
 for(const [L,t] of [[S,0n],[D,259n],[E,0n]]){
   const prod=L.reduce((v,s)=>v*((b**BigInt(s)-1n)/(b-1n)),1n);
   const g=L===E&&(b%59n===22n||b%59n===51n)?59n:1n;
   ok(gcd(b**t*evalpoly(R,b),prod)===g);
 }
}
ok(norm(29)===59n**2n&&evalpoly(R,22n)%59n===0n&&(22n**29n-1n)%59n===0n);
function gcdpoly(q,p) {
  const m=x=>((x%p)+p)%p, tr=a=>{while(a.length&&a.at(-1)===0n)a.pop();return a};
  function power(x,n){let y=1n;while(n){if(n&1n)y=m(y*x);x=m(x*x);n>>=1n}return y}
  let a=tr(R.map(m)),b=Array(q).fill(1n);
  while(b.length){let v=power(b.at(-1),p-2n);for(let j=a.length-b.length;j>=0;j--){let c=m(a[j+b.length-1]*v);for(let i=0;i<b.length;i++)a[j+i]=m(a[j+i]-c*b[i]);} [a,b]=[b,tr(a)]}
  let v=power(a.at(-1),p-2n);return a.map(x=>String(m(v*x)));
}
ok(String(gcdpoly(29,59n))==="1,45,1");
ok(String(gcdpoly(53,23n))==="1,10,20,10,1");
```
