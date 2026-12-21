# Depth sixteen: exact Frobenius census with the generator unmarked

Extending [the eight-rung computation](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/research/frobenius-depth-eight-unmarked-jordan-generator-census.md), at full rank and depth 16 there are **2^2040** maximal pure-switching chart classes modulo affine relabelings taking J to any odd power. Identifying global converse gives **2^2039**. No such affine class is self-converse.

The fixed-generator result was [2^2043](https://github.com/eliottcassidy2000/math/blob/fa95a63858f458f9d5b41083d777cd57c47978ca/research/frobenius-all-dyadic-clock-chart-unmarked-exact-count.md). Here the high form with parameter 1+u again represents the only orbit of maximal supports. Its support stabilizer modulo J has 128 elements when the generator can be renamed; each of the eight odd powers has 16 representatives. The support has 32768 directions and 2048 Jordan orbits. There is one allowable lift class and a residual order-two sign action, so 2^2047 switching classes before dividing by the 128 relabelings. Every nonidentity relabeling is free even when optionally composed with converse. Divide by 128, or by 256 when converse is included.

The exact replay constructs the canonical square form and enumerates the units a for which P(x)=a x(J^k−1) preserves it, up to multiplication by a clock power. It suffices to test basis values and polar pairs. For each nonidentity P, form the same linear F2 equations as at depth 8, with one variable for each retained orbit, sixteen variables for a linear switching character, and a final variable for possible global converse. Row reduction finds an inconsistent system for all 127 representatives, even allowing that last variable. The identity composed with converse fails on the retained support triangle exhibited in [the general converse obstruction](https://github.com/eliottcassidy2000/math/blob/453ca5bbecfad1ac89319e03e15b789b5766ec79/research/euler-frobenius-dyadic-affine-census-with-converse.md). No enumeration of 2^2047 orientations is used. This is a finite-depth result, not a general proof of freeness for unmarked generators.

```js
const n=16,N=1<<n,M=N-1;
const par=x=>{x^=x>>>8;x^=x>>>4;return 0x6996>>(x&15)&1};
function mul(x,y){let a=0;while(y){if(y&1)a^=x;x=x<<1&M;y>>>=1}return a}
function subst(x,s){let a=0,y=1;while(x){if(x&1)a^=y;y=mul(y,s);x>>>=1}return a}
const basis=Array.from({length:n},(_,i)=>1<<i), u=mul(4,M);
let F=1;for(let i=1;i<n/2;i++)F=mul(F,3);F=mul(F,1^u);
const B=(i,j)=>(mul(mul(F,subst(basis[i],M^1)),basis[j])>>(n-1))&1;
const rows=basis.map((_,i)=>basis.reduce((z,_,j)=>z|((j>i?B(i,j):j===i&&i>0?B(i-1,i):0)<<j),0));
function C(x,y){let a=0;while(x){const i=31-Math.clz32(x&-x);a^=par(rows[i]&y);x&=x-1}return a}
const q=Uint8Array.from({length:N},(_,x)=>C(x,x));const S=Array.from({length:N},(_,x)=>x).filter(x=>q[x]&&(x&-x)!==1<<(n/2));
const J=x=>mul(3,x),p=[1];for(let i=1;i<n;i++)p.push(J(p.at(-1)));
function form(P){const R=basis.map((x,i)=>basis.reduce((z,y,j)=>z|((j>i?(C(P(x),P(y))^C(x,y)):0)<<j),0));return x=>{let a=0,y=x;while(y){let i=31-Math.clz32(y&-y);a^=par(R[i]&x);y&=y-1}return a}}
const hj=form(J),O=new Int32Array(N).fill(-1),z=new Uint8Array(N);let o=0;
for(const x of S)if(O[x]<0){let y=x,h=0;do{O[y]=o;z[y]=h;h^=hj(y)^(y>>(n-1));y=J(y)}while(y!==x);if(h)throw Error("lift");o++}
const U=[];for(let k=1;k<n;k+=2){const sj=basis.map(x=>subst(x,p[k]^1));for(let a=1;a<N;a+=2){if(p.some(b=>mul(a,b)<a))continue;const PB=sj.map(x=>mul(a,x));if(PB.some((x,i)=>q[x]!==q[basis[i]]))continue;let ok=true;outer:for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(q[PB[i]^PB[j]]!==q[basis[i]^basis[j]]){ok=false;break outer;}if(ok)U.push([k,a,PB]);}}
if(S.length!==32768||o!==2048||U.length!==128)throw Error('fixture');
const tab=[];for(const [k,a,PB] of U){if(a===1&&k===1)continue;const P=x=>{let v=0;while(x){v^=PB[31-Math.clz32(x&-x)];x&=x-1}return v};const h=form(P);const sys=new Map();let bad=0;for(const x of S){const y=P(x);let r=(1n<<BigInt(O[x]))^(1n<<BigInt(O[y]))^(BigInt(x)<<BigInt(o))^(1n<<BigInt(o+n));let b=h(x)^z[x]^z[y];while(r){let j=r.toString(16).length*4;while(!(r>>BigInt(j)&1n))--j;if(!sys.has(j)){sys.set(j,[r,b]);break}const [s,t]=sys.get(j);r^=s;b^=t}if(!r&&b){bad=1;break;}}tab.push([k,a,bad]);}if(tab.length!==127||tab.some(([, ,bad])=>!bad))throw Error('fixed class');
```
