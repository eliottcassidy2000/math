# A mixed rail first fails at the fourth 11-adic digit

The [odd triangle](fermat-mixed-signed-rail-odd-root-triangle_20261215.md) first fails modulo 11²; the [shared root-trie rule](fermat-mixed-rail-root-trie-exact-local-density.md) says that in general one must keep deeper common digits. The following exact packet shows that digit four can be the first obstruction at an actual Fermat scale.

Let M=2^64, f(h)=1+2Mh−h², and take signs −+++−−+− in 4h_(i+1)=3h_i+(ε_i−ε_(i+1))/2. The integral starts are h₀≡12907 mod 16384. Test phases 0,4,7. Allowing zeros, the complete residue sets satisfying all three square tests are 4 mod 11, 48 mod 121, 411 mod 1331, and **empty mod 14641**. The two-test witnesses h₀=0 (phases 0,4), 5 (0,7), and 1 (4,7) give nonzero squares at 11 and therefore survive for their selected pair at every 11-adic depth.

## What the last digit detects

At h₀=4 mod 11 the values are (3,0,0). The two root branches agree for three digits at 411 mod 1331. Their unique roots mod 14641 are 13721 at phase 4 and 9728 at phase 7. Any lift of 411 gives at least one value of valuation exactly three, so it cannot be a square.

The structural rule is simple. Suppose two functions have simple roots α,β with v_p(α−β)=e odd, their derivative unit squareclasses are opposite, and the other tests are unit squares throughout the shared p-ball. For an address at distance of valuation k<e from α, the two normalized h−root factors agree mod p. If k is odd neither value is square; if k is even the opposite derivative classes still prevent simultaneous squares. Inside the common root cell at depth e, both vanish mod p^e, but modulo p^(e+1) at least one has odd valuation e. Thus this branch first dies at digit e+1. In the packet the phase-4 and phase-7 derivatives mod 11 are 9 and 6, respectively, square and nonsquare. This is not an odd-cycle product calculation.

Write M_r=2^(2^(r−1)). The same certificate repeats for r≡7 mod 2420, r≥2. Indeed ord_(11^4)(2)=10·11³ because 2^10−1=1023 has valuation one. For r≥2 divide the exponent comparison by two; the order of 2 mod 5·11³ is lcm(4,10·11²)=2420. This is a local exclusion of one prescribed packet, not of an unmarked offset or a conclusion on prime counts.

## Replay

```js
const p=11,m=p**4,E=[-1,1,1,1,-1,-1,1,-1],I=[0,4,7];
const md=(a,n)=>(a%n+n)%n;
const M=Number((2n**64n)%BigInt(m)), inv=10981;
if(4*inv%m!==1||M!==1666)throw "input";
const C=[[1,0]];
for(let i=1;i<E.length;i++){
 const [a,b]=C.at(-1);
 C.push([md(inv*3*a,m),md(inv*(3*b+(E[i-1]-E[i])/2),m)]);
}
const v=(i,x,n)=>{
 const [a,b]=C[i],y=md(a*x+b,n);
 return md(1+2*M*y-y*y,n);
};
const levels=[];
for(let d=1;d<=4;d++){
 const n=p**d,S=new Set(Array.from({length:n},(_,x)=>x*x%n));
 levels.push(Array.from({length:n},(_,x)=>x).filter(x=>I.every(i=>S.has(v(i,x,n)))));
}
if(JSON.stringify(levels)!=="[[4],[48],[411],[]]")throw "levels";
const q=Array.from({length:p},(_,j)=>411+1331*j);
if(q.filter(x=>v(4,x,m)===0).join()!=="13721"||q.filter(x=>v(7,x,m)===0).join()!=="9728")throw "roots";
const S=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
for(const [x,i,j] of [[0,0,4],[5,0,7],[1,4,7]])if(!S.has(v(i,x,p))||!S.has(v(j,x,p)))throw "pair";
const heads=[];for(let h=0;h<4**(E.length-1);h++){let x=h,i=1;for(;i<E.length;i++){
 const a=3*x+(E[i-1]-E[i])/2;if(a%4)break;x=a/4;
}if(i===E.length)heads.push(h);}
if(heads.join()!=="12907")throw "cylinder";
```
