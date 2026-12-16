# The first nonic board has no four-hole decic: an all-shape lattice exclusion

The [nonic onset](https://github.com/eliottcassidy2000/math/blob/be348a57eb43b5e26ac2ff9fc7783aa925ab4f72/research/gilbreath-four-hole-nonic-exact-onset-4194304.md) is 2^22. No minimum-sign four-hole frozen probe at that width cancels degree ten. The next possible dyadic width is at least 2^23.

Use the [four-hole binomial lattice](https://github.com/eliottcassidy2000/math/blob/dbdd3568c8b845af3f2090e579a9edac54938748/research/gilbreath-four-hole-octic-all-shape-binomial-lattice.md) through degree ten instead of eight. Write Q=(1−X)^3(X^4−1), y=X^8−1. A reversal changes an even multiple of Q times an integral power of (1+y). The full baseline divided by two is integral in coefficients Qy^0 through Qy^6 because b=2^19 and binom(b,j+1) is even for j≤6. A shift of the hole pattern by two block positions multiplies the local correction by 1+y, an integral unit on the truncated jet. Thus testing even and odd positions includes every physical placement.

The earlier necessary fences 4|xz and (8x−2)z≤b give the finite gap scan. For each parity and each balanced lone sign mask, successively eliminate degrees 4 through 10 of the correction with even multiples of Qy^k. The 2,028,427 charts have no integral jet at all. The lower widths are already impossible for degree nine. These are frozen probes, not prime-gap realizations.

```js
function leaves(b){
const C=[0n,0n,0n,-1n],D=[0n,0n,2n,1n],q=[0n,0n,0n,0n,-4n,-6n,-4n,-1n,0n];
function conv(a,b){let c=Array(11).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<11;j++)c[i+j]+=a[i]*b[j];return c}
function bin(n,k){if(k<0)return 0n;let v=1n;for(let j=0;j<k;j++)v=v*(BigInt(n)-BigInt(j))/BigInt(j+1);return v}
const y=Array.from({length:11},(_,i)=>i?bin(8,i):0n),p=[q.concat(0n,0n)];while(p.length<7)p.push(conv(p.at(-1),y));
function test(H){if(H.slice(0,4).some(Boolean))return false;for(let k=0;k<7;k++){const v=H[k+4],d=p[k][k+4];if(v%(2n*d))return false;const a=v/d;for(let j=k+4;j<11;j++)H[j]-=a*p[k][j]}return true}
let matches=[],tested=0;
for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;z<=Math.floor(b/(8*x-2));z++){if(x*z%4)continue;
for(let e=0;e<2;e++){
const Z=[e,e+x,e+z,e+x+z],L=Z.map(i=>i^1).filter(i=>!Z.includes(i)),f=Array(11).fill(0n);
function add(A,i,c,k){for(let j=2;j<11;j++)A[j]+=c*bin(4*i,j-k)}
for(let h=0;h<4;h++){const i=Z[h],d=h===0||h===3?1n:-1n;add(f,i,2n*d,2);add(f,i,d+BigInt(i%2?1:-1),3)}
for(let mask=0;mask<1<<L.length;mask++){if(mask.toString(2).replaceAll('0','').length!==L.length/2)continue;const H=f.slice();for(let j=0;j<L.length;j++){const i=L[j],l=mask>>j&1?1:-1;add(H,i,BigInt((i%2?1:-1)-l),3)}tested++;if(test(H))matches.push([x,z,e,mask])}
}}
return {b,tested,matches};
}
const r=leaves(524288);
if(r.tested!==2028427||r.matches.length) throw Error(JSON.stringify(r));
```
