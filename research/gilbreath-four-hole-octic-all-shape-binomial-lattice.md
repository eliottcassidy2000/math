# Four-hole octic screen: no dyadic width below 524288

The [fourth-power-sum screen](https://github.com/eliottcassidy2000/math/blob/290f270de911c33481d149f2adbdd92dd5352ae4/research/gilbreath-four-missing-octic-exclusion-16384.md) and [short-gap-three obstruction](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/research/gilbreath-octic-gap-three-8192-divisibility.md) can be combined in one all-shape test. It removes both the translation and the width from the local integrality calculation. Only the independent cardinality budget retains the width.

In the minimum-sign frozen model, write P=8b, and the four holes as a,a+x,a+z,a+x+z with endpoint signs positive; 1≤x<z. After translating by even blocks take a=e in {0,1}; the physical full-pair bank becomes a consecutive length-b interval of possibly signed indices. Use u for the probe variable, y=u−1, T=u⁸−1, M=u^(4e)(1−u^(4x))(1−u^(4z)), and L for the signed lone-partner polynomial. The excluded pair index set is E. Let F be the baseline polynomial over the entire length-b interval of pair indices, and R the reversal polynomial, each expressed in T using monomials (1+T)^j. The [frozen quotient identity](https://github.com/eliottcassidy2000/math/blob/3061111a3c466571f441b0f731878a9db82d754e/research/gilbreath-four-missing-blocks-quintic-onset-sextic-cutoff.md) gives the exact octic condition:
$$
2R \equiv F-\sum_{j\in E}(1+T)^j-\frac{(u+1)M/(u-1)-L}{u^4-1}\pmod {T^5}.
$$
Indeed the original probe has a fixed double zero; the displayed operation uses two further powers of y out of the seven required of the quotient. The constant term in the numerator of the last fraction vanishes by lone-sign balance.

For b a multiple of 8, the coefficients through degree four of F are even: before translation they are binom(b,k+1), and translation multiplies by an integral unit (1+T)^s. Thus the rational target for R has integral binomial moments iff it does with F erased. This subsumes the separate tests on ordinary first through fourth power sums. In fact it is the *exact* local lattice test, not just necessary modular screens: any five consecutive available pair indices give a unimodular basis in the first five binomial coordinates by finite differences. Such a run exists for b≥32 with at most four blocked pair slots. This converse allows arbitrary signed integer multiplicities on those indices, **not** physical 0/1 flips.

The [first-moment fence](https://github.com/eliottcassidy2000/math/blob/009af09e60d685188226ca40b6fae756ec68b446/research/gilbreath-four-missing-sextic-two-moment-cap-2048.md) requires (8x−2)z≤b, and the sextic test already requires 4|xz. For b≤32768, none of the 8285 eligible shapes at the upper endpoint passes the local lattice test. The lower dyadic widths b<8 are already excluded by the known septic lower bound. At b=65536, after enforcing 0≤R(0)≤b−|E|, exactly three shapes remain, each with two translation parities: (16,320), (32,192), (64,128); their required numbers of reversals are 12302, 8158, 126. None is asserted physically realizable. This tightens the previous lower bound from 32768 to 524288 in the minimum-sign four-hole model, not on actual primes.

## Replay
The code uses the integral equivalent in y, subtracting one T-basis term at a time. Its diagonal pivots are 8^(j+1). No modular truncation or floating-point moment computation is used.

```js
function atlas(b){
const mod=x=>x;
function bin(n,k){let s=1n;for(let i=0;i<k;i++)s=s*BigInt(n-i)/BigInt(i+1);return s}
function prod(a,b){return Array.from({length:5},(_,i)=>mod(a.slice(0,i+1).reduce((s,v,j)=>s+v*b[i-j],0n)))}
let d=[4n,6n,4n,1n,0n], t=[0n,8n,28n,56n,70n], piv=[];
for(let i=0;i<5;i++){piv.push(d.map(v=>2n*v));d=prod(d,t)}
const hits=[];let visited=0;
for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;(8*x-2)*z<=b;z++){
 if(x*z%4)continue;visited++;
 for(let e=0;e<2;e++){
 const Z=[e,e+x,e+z,e+x+z], E=[...new Set(Z.map(i=>i>>1))], L=Z.map(i=>i^1).filter(i=>!Z.includes(i)), masks=L.length==4?[3,5,6,9,10,12]:L.length==2?[1,2]:[0];
 const C=Array.from({length:7},(_,i)=>Z.reduce((s,u,j)=>s+(j==0||j==3?1n:-1n)*bin(4*u,i),0n));
 const D=Array.from({length:5},(_,i)=> E.reduce((s,j)=>s+bin(8*j,i),0n));
 const E0=prod([4n,6n,4n,1n,0n],D);
 for(const mask of masks){const R=Array.from({length:5},(_,i)=>mod(L.reduce((s,u,j)=>s+(mask>>j&1?1n:-1n)*bin(4*u,i+1),0n)-2n*C[i+2]-C[i+1]-E0[i]));
 let ok=true;
 for(let i=0;i<5;i++){let d=piv[i][i];if(R[i]%d){ok=false;break}let c=R[i]/d;for(let j=i+1;j<5;j++)R[j]=mod(R[j]-c*piv[i][j]);}
 if(ok){
 const ell=L.reduce((s,i,j)=>s+(mask>>j&1?1:-1)*i,0);
 const n=b-E.length, r=(n+ell-8*x*z)/2;
 if(Number.isInteger(r)&&r>=0&&r<=n)hits.push([x,z,e,mask,r]);}
 }
 }}
return {visited,total:hits.length,shapes:[...new Set(hits.map(h=>h.slice(0,2).join(",")))],hits:hits.slice(0,60)};
}
const a=atlas(32768), b=atlas(65536);
if(a.visited!==8285 || a.total!==0 || b.visited!==17994 ||
   b.total!==6 || b.shapes.join(";")!=="16,320;32,192;64,128")
 throw Error("replay mismatch");
```
