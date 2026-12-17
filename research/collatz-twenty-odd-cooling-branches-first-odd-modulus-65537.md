# 65,537 is the first odd modulus that sees the two twenty-odd cooling branches

Take the [one marked length-29 repair ray](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md), with fundamental unit \(\varepsilon\), base exponent 494 and stride \(F=\varepsilon^{24576}\). Exponent indices \(k\) even and odd give exactly three and two cooling halves respectively. On each parity class keep the seed, the common second-cooling landing, both actual incoming parent values (the original even parent and the fresh odd parent), and the smaller square rival. **For every odd modulus \(m<65537\), the sets of joint residues of these five named heights agree. At \(m=65537\), even the seed alone gives disjoint residue sets.** This statement is for those two cooling classes on the specified repair ray, not a census of all length-29 repairs.

## The lower bound includes composite moduli and integral division

In the quadratic ring of radicand \(K=20945872230\), the norm-one unit group mod an odd prime \(p\) has order \(p-1\) or \(p+1\) for split or inert \(p\). In the ramified case it has order \(2p\): in dual-number coordinates \(a+b\eta\), \(\eta^2=0\), the norm is \(a^2\). Modulo an odd prime power the reduction kernel has odd order. Therefore \(F=\varepsilon^{3\cdot 2^{13}}\) can have even order at an unramified odd prime power only if \(p-1\) or \(p+1\) is divisible by \(2^{14}\). The first possible prime is 65,537 (exact primality and lower candidate check in the replay).

To transfer residues of integral heights, do not merely reduce the Pell variables mod \(m\) and divide. Put \(D=2^{22}+3^{20}\), so \(K=6D\), and work first modulo \(27Dm\), which also controls the divisions in the chart. Every extra odd divisor from \(27D\) is ramified, so for \(m<65537\) the order of \(F\) modulo \(27Dm\) is odd. Thus its even powers and odd powers are the same set, also on any positive tails in the two index classes. In particular their marked coordinates agree as sets before dividing by odd factors. The chord root is \(X/2^{15}\) and the rival root is \(Y/9\); the seed is \(2^{20}(4(X/2^{15})^2+5)/D-1\), the landing is \((3^{20}u-1)/4\), and the two parents of that landing are \(2y\) and \((2y-1)/3\). Congruence in the lifted ring preserves them all after the indicated divisions.

## Why squaring does not hide the first separator

The continued-fraction period of \(\sqrt K\) is 11,314. At \(p=65,537\), its norm-one unit is \((4343,38227)\), and the stride \(F\) is \((2040,62268)\) with \(F^4=-1\), so its order is 8. The prime splits, and the norm \(N=4837154307850\) is a nonsquare mod \(p\).

Write the two split coordinates of a marked point as \(u_*,N/u_*\), both nonzero. In the first split coordinate the translates by even and odd powers of \(F\) are disjoint. To lose this distinction after recording the seed, the two points would have to agree up to sign or conjugation: the seed determines \(X^2\), the norm then determines \(Y^2\), and sign and conjugation account for the four sign choices. Overall sign cannot identify the two sets, since \(-1=F^4\) is an even power. Conjugation changes the first coordinate by the factor \(N/u_*^2\), a nonsquare. But every power of the stride is a square in the split field, since the stride exponent is even. So conjugation cannot identify the two phases either. The odd-modulus threshold is exact even with unsigned heights and both incoming parents retained. No general Collatz descent follows.

## Replay

```js
const D=20945872230n;
function prime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1}
function candidates(L){let out=[];for(let n=1;n*16384-1<=L;n++)for(let p of [n*16384-1,n*16384+1])if(p<=L&&prime(p))out.push([p,n,(p>n*16384?1:-1)]);return out}
function unit(mods){
 const A=144726n;
 if(!(A*A<=D&&(A+1n)*(A+1n)>D))throw Error("sqrt "+A);
 let m=0n,d=1n,a=A,pp=1n,p=0n,qq=0n,q=1n;
 // period first, then convergent. Norm-one convergent index L'-1.
 const C=[A];do{m=d*a-m;d=(D-m*m)/d;a=(A+m)/d;C.push(a);}while(a!==2n*A);
 let L=C.length-1,period=L*(L%2?2:1);
 return [L,mods.map(M=>{let P=1n,p=0n,Q=0n,q=1n;for(let i=0;i<period;i++){let a=i===0?A:C[1+(i-1)%L];[P,p]=[(a*P+p)%M,P];[Q,q]=[(a*Q+q)%M,Q];}return [P,Q]})];
}
function mul([x,y],[z,w],m){return [(x*z+D*y*w)%m,(x*w+y*z)%m]}
function pow(e,k,m){let a=[1n,0n];for(;k;k>>=1n){if(k&1n)a=mul(a,e,m);e=mul(e,e,m)}return a}

const p=65537n,N=4837154307850n,[L,[C,E]]=unit([294912n,p]);
if(L!==11314||C.join()!=="279035,261042"||E.join()!=="4343,38227")throw Error("continued fraction");
const F=pow(E,24576n,p);
if(F.join()!=="2040,62268"||pow(F,4n,p).join()!=="65536,0")throw Error("stride");
if(pow([D%p,0n],(p-1n)/2n,p).join()!=="1,0"||pow([N%p,0n],(p-1n)/2n,p).join()!=="65536,0")throw Error("square classes");
if(JSON.stringify(candidates(Number(p)))!=="[[65537,4,1]]")throw Error("earlier prime");
```
