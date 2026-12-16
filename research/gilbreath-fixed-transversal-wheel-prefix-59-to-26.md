# A smaller fixed prefix for every nontrivial eighth-power tiling prime

The [fixed 424:295 chart](https://github.com/eliottcassidy2000/math/blob/18f3231196e3607721fec240ae7050d16fd73e84/research/gilbreath-fixed-ratio-uniform-exact-eighth-power-wheel-minimum.md) forces two old addresses into one character class. The same mechanism works at **C:K=59:26**, with middle gap 189 and total span 2088 in primitive units. It gives exact full-arm minimum (p−1)/8−1 at every eighth-power transversal prime p>17.

## The collision 360/343

Keep the width-eight alternating block on letter 1 and full block on letter 5, and recenter at the right end. The eight extra prefix offsets outside the old full tile have absolute values
```
2088, 2003, 1944, 1859, 1800, 1715, 1656, 1571.
```
The marked ratio 1800/1715 is 360/343 = 2³·3²·5/7³. Let a,b,c,d be the eighth-power character exponents of 2,3,5,7 mod 8. Because p≡1 mod 8 the quadratic character of 2 is 1, so a is even. The requirement that 1,…,8 exhaust the eight classes forces a∈{2,6}, and b,c,d odd. The odd class list is b,a+b,c,d; its sum is zero mod 8. Thus
```
3a+2b+c−3d = 2a−4d = 0 mod 8.
```
The two old addresses have equal eighth-power color. For p>2088 all 17 prefix residues are distinct. Exactly n−2 full arms, for n=(p−1)/8, would need to cover the remaining 8(n−2) positions disjointly. They contribute one of every color each, but the extra old points are not balanced. The lower bound rises to n−1; the full eighth-power tiling with the prefix tile dropped supplies n−1. Its retained tiles all have a private hole, since any second entirely old tile would make the extra points balanced. The short prime scan below verifies that 17 is the only eighth-power transversal prime at or under 2088.

A genuinely fixed physical prefix is C=59S, K=26S with **S=1430**. The primitive prefix fills exactly the 2, 5, 11 and 13 wheels among primes through 17. Hence this is the least positive integer dilation making that prefix admissible. At the chosen larger p the scale is a unit. To kill every other relevant wheel choose each full mark zero modulo that prime, including 3 (choose full-phase letters 2 mod 3). When the prime divides K it already divides C, since the only prime factors introduced by primitive K are 2 and 13, both in S. CRT then chooses the specified tile at p and the stationary marks elsewhere. Increasing the letters in those classes enforces both first hits, since C<3K and each new mark can exceed 2(C+5K). This holds for a fixed prefix, and no primes are claimed at its physical addresses.

## Sharp within the universal product-character test

Use this specific sufficient test: enumerate all tuples a,b,c,d with even a and with 0,a,b,2a,c,a+b,d,3a distinct mod 8. Two extra offsets certify a collision if their signatures agree at every such tuple, after also requiring the same exponent mod 8 at every prime other than 2,3,5,7. This last rule never assumes any extra residue-symbol relation. Among primitive pairs 0<C<3K, C≡K≠0 mod 3, the unique minimizer in this test is 59:26 for **both** primitive span and primitive middle gap. This is not a minimum over every prefix proof, every physical dilation, or relations not included in the test. The replay searches the union of the two benchmark regions; span is at most 16 times middle gap, so neither contender escapes the finite scan.

```js
const T=[];
for(let a of [0,2,4,6])for(let b=0;b<8;b++)for(let c=0;c<8;c++)for(let d=0;d<8;d++)if(new Set([0,a,b,2*a%8,c,(a+b)%8,d,3*a%8]).size===8)T.push([a,b,c,d]);
const U=16*1900,spf=new Uint32Array(U+1);for(let i=2;i<=U;i++)if(!spf[i])for(let j=i;j<=U;j+=i)if(!spf[j])spf[j]=i;
const cache=Array(U+1);for(let x=1;x<=U;x++){let v=x,e=[0,0,0,0],rest=1;while(v>1){let p=spf[v],k=0;while(v%p===0){v/=p;k++}const i=[2,3,5,7].indexOf(p);if(i>=0)e[i]=k;else rest*=p**(k%8);}cache[x]=rest+":"+T.map(t=>t.reduce((a,v,i)=>a+v*e[i],0)%8).join("");}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let s=19764,h=1899,A=[],B=[];
for(let k=1;k<=Math.floor(U/44);k++)for(let c=1;c<3*k&&16*c+44*k<=U;c++){let R=16*c+44*k,H=c+5*k;if(R>s&&H>h||c%3!==k%3||!c%3||gcd(c,k)>1)continue;
const a=Array.from({length:8},(_,i)=>(16-i)*c+(44-Math.ceil(i/2))*k), good=a.flatMap((x,i)=>a.slice(i+1).filter(y=>cache[x]===cache[y]).map(y=>[x,y]));if(!good.length)continue;
if(R<=s){if(R<s)A=[];s=R;A.push([c,k,R,H,good]);}
if(H<=h){if(H<h)B=[];h=H;B.push([c,k,R,H,good]);}
}
if(JSON.stringify(A)!=='[[59,26,2088,189,[[1800,1715]]]]'||JSON.stringify(B)!==JSON.stringify(A))throw Error([A,B]);
const prime=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1;};
function pow(x,e,p){let z=1;while(e){if(e%2)z=z*x%p;x=x*x%p;e=Math.floor(e/2);}return z;}
const ps=[];
for(let p=17;p<=2088;p+=8)
 if(prime(p)&&new Set(Array.from({length:8},(_,j)=>pow(j+1,(p-1)/8,p))).size===8)ps.push(p);
if(String(ps)!=="17")throw Error(ps);
const bad=[];
for(const p of [2,3,5,7,11,13,17]){
 let x=0,A=new Set([0]);
 for(let i=0;i<16;i++){x+=i<8?(i%2?59:85):189;A.add(x%p);}
 if(A.size===p)bad.push(p);
}
if(String(bad)!=="2,5,11,13")throw Error(bad);
```

The [marked shape versus free cap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/free-wheel-cap-versus-common-pattern-translation.md) cautions that these are two different objective functions; both happen to have the same winner here. The [Artin wheel price](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-gilbreath-artin-prime-wheel-price.md) compares shared and independent start phases; the present CRT guarantees one omission per other wheel for the entire bank. The [quotient-log test](https://github.com/eliottcassidy2000/math/blob/cf8b02a146f073d978e74254d75750edfa3ebfe5/research/gilbreath-quotient-log-moments-close-two-equal-ratio-wheel-exceptions.md) is useful when the elementary color balance survives; choosing this ratio makes that extra test unnecessary.
