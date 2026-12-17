# The 14-odd Pell reflection preserves the full incoming-edge mark

The [14-odd second-cooling repair](https://github.com/eliottcassidy2000/math/blob/3b5e8ce5117bd70b12c0ddb7b0116b704fb53f37/research/collatz-fourteen-odd-sharp-22-all-rays-square-triangle-veto.md) has four marked rays in two conjugate families A and B. [The Slack question](https://app.slack.com/archives/C0CR5PHT4LR/p1797495379468269) asks whether the signed incoming edges distinguish the partners. **They do not.** Within each family ordinary conjugation and exponent reflection preserve the entire marked repair, not just its squares. Between A and B, modulus **11** is the first separating modulus even if the observer sees the two actual incoming parents along with the three original heights. The combined bank of every smaller modulus is also blind.

## Exact reflection of the actual edges

Let U=ε^9216 for the positive fundamental unit ε. With S the marked starter of the positive-coordinate sign, its partner is T=U·conj(S): the two initial exponents add to 9216 in both A (2684+6532) and B (3057+6159). Thus
```
T U^h = conj(S U^(−h−1)).
```
Ordinary conjugation keeps the chord-root coordinate X and changes the sign of the rival-root coordinate Y. The chord root is X/2048; the signed rival root is Y/9. Hence n=2^14u−1, y=(3^14u−1)/4, z=(Y/9)^2, and u=(4(X/2048)^2+5)/4848505 are exactly unchanged at reflected exponents. The original incoming predecessor is **2y**, even; the fresh incoming predecessor is **(2y−1)/3=(3^13u−1)/2**, odd. These named parent values and their edge labels are exactly unchanged, as is every intermediate vertex of the prescribed 22-step reverse word. The sign of a chosen square root is not the sign of an incoming edge. This identity is on the two-sided exponent parameter, not a pairing of the two nonnegative exponent tails term by term.

## The first joint register that separates A from B

Track the five coordinates (n,y,z,even parent,odd parent). To rule out a bank of all moduli below 11, it suffices to keep the **joint** tuple modulo lcm(2,…,10)=2520. After accounting for the divisions in the height formulas, the marked state has a 144-step replay period at this precision in each family. Their five-coordinate tuples form the **same 12-element set** modulo 2520, so there is no small-modulus correlation left for a decoder to use. Conjugation transfers the same statement to the two partner rays. Modulo 11 each family is frozen, with tuples respectively
```
A: (8,1,5,2,4)
B: (3,0,4,0,7).
```
Even the seed alone distinguishes them mod 11, but the lower bound used the full marked tuple. This does not claim that adding all intermediate vertices to the observer preserves the mod-11 minimum across A and B.

```js
const d=14545515n,A0=[791896980254742280n,207636708438013n],B0=[35188258203397709328963832848395602523686699331229697771306029480702125n,9226419965220791803087713465156386113174635615724369879361978877522n],eps=[62165475726673982425678603004517676584303453569340922954907810707231738264771792835691424318137626n,16299891375034046129279218739865228093746610952934497217399670221736698020004057828236992393485n];
const mod=(a,m)=>(a%m+m)%m, gcd=(x,y)=>y?gcd(y,x%y):x;
const lcm=(x,y)=>x*y/gcd(x,y);
const mul=(a,b,m)=>[mod(a[0]*b[0]+d*a[1]*b[1],m),mod(a[0]*b[1]+a[1]*b[0],m)];
function power(k,m){let a=[1n,0n],b=eps;for(;k;k>>=1){if(k&1)a=mul(a,b,m);b=mul(b,b,m);}return a;}
function inv(x,m){for(let i=1n;i<m;i++)if(x*i%m===1n)return i;throw Error("not unit");}
function part(x,m){let y=1n,g;while((g=gcd(x,m))>1n){x/=g;y*=g;}return y;}
function cycle(B,k,m,parents){
 const n=parents?2n*m:m,D=4848505n, g=part(D,n),H=n*g;
 const a=part(2048n,H),b=part(9n,m),M=lcm(H*a,m*b);
 const start=mul(B,power(k,M),M),step=power(9216,M);
 const iv=inv(2048n/a,H), iw=inv(9n/b,m), id=inv(D/g,n);
 let z=start,count=0;const out=new Set();
 do{
   if(z[0]%a||z[1]%b)throw Error("root");
   const c=mod(z[0]/a*iv,H),r=mod(z[1]/b*iw,m);
   if((4n*c*c+5n)%g)throw Error("seed");
   const u=mod((4n*c*c+5n)/g*id,n);
   const x=mod(16384n*u-1n,m),y=mod(c*c-x,m),v=mod(r*r,m);
   const row=[x,y,v];
   if(parents){if(u%2n!==1n)throw Error("branch");row.push(mod(2n*y,m),mod((3n**13n*u-1n)/2n,m));}
   out.add(row.join(","));
   z=mul(z,step,M); count++;
 }while(z.some((x,i)=>x!==start[i]));
 return [count,[...out].sort()];
}
const A=cycle(A0,2684,2520n,true), B=cycle(B0,3057,2520n,true);
if(A[0]!==144||B[0]!==144||A[1].length!==12||
 JSON.stringify(A[1])!==JSON.stringify(B[1]))throw Error("joint smaller bank");
if(cycle(A0,2684,11n,true)[1].join()!=="8,1,5,2,4"||
 cycle(B0,3057,11n,true)[1].join()!=="3,0,4,0,7")throw Error("mod 11");
```

The modular replay divides only after storing sufficient precision at all prime factors of the requested modulus. In particular the odd parent uses u modulo twice the requested modulus. Compare the [reciprocal square-drop reflection](https://github.com/eliottcassidy2000/math/blob/8042b336abac8a4ad606969f7e1c1935d51e6/research/collatz-reciprocal-square-drop-global-pell-phase-reflection.md), the [signed table splice](https://github.com/eliottcassidy2000/math/blob/6ea08b352fbc58bff19fb41dc7b2075c5b470c40/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md), and the [shared-root phase archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md). They motivate keeping the actual ordered parent values instead of an unmarked sign.
