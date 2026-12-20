# Six-erasure trace banks: Gold32 dual-plane blocking

The [six-erasure bracket](https://github.com/eliottcassidy2000/math/blob/b19e27f69c6c59d77056cdc512a0cf86f2aaaa36/research/gauss-elliptic-six-erasures-29-excluded.md) is 30–33. Two exact carrier restrictions follow, not an unrestricted exclusion.

## Gold trace carrier

In F32=F2[t]/(t^5+t²+1) use evaluation words Tr(a x+b x³)+c, with a,b in F32 and c in F2. The 2048 distinct words have weights 0,12,16,20,32 with multiplicities 1,496,1054,496,1. This is a concrete [32,11,12] extended BCH/Gold-type trace code. Ambient distance 12 is optimal even at dimension nine ([Grassl](https://www.codetables.de/BKLC/BKLC.php?k=9&n=32&q=2)). Each word has Boolean degree≤2; products of two have degree≤4 in five Boolean variables, hence sum to zero over the cube. The carrier is self-orthogonal.

A named row must leave a dimension-eight distance≥7 outside code. Its residual is even, by self-orthogonality, so actually needs distance≥8; length 19 is too short ([optimal 19,8](https://www.codetables.de/BKLC/BKLC.php?k=8&n=19&q=2)). Thus only weight 12 can be eligible at 32. No one-coordinate shortening (length31) works at dimension nine either.

Affine permutations x↦αx+β preserve the carrier (trace of the new x² term is linear). One weight-12 selector t=35 has an affine orbit of size 496, exactly all weight-12 words. For this representative, exactly 180 competitors other than 0,t have outside weight <7. A dimension-nine subcode is the simultaneous kernel of two independent linear forms f,g in F2^11. To contain t both vanish there; to make t eligible neither can vanish *simultaneously* on any of the bad 180 selectors. Enumerate all [10 choose 2]_2=174,251 unordered dual planes in t's annihilator. None avoids the bad set! Thus **not even one named row can be eligible in any dimension-nine subcode of this carrier**. Maximum ambient distance is not enough.

```js
function carrier(){
const pc=n=>{let s=0;for(;n;n&=n-1)s++;return s};function mul(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&32)a^=37}return r}function tr(x){let t=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);t^=y}return t}let B=[];for(let i=0;i<11;i++){let v=0;for(let x=0;x<32;x++){let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;v|=y<<x}B.push(v)}let W=[0];for(let b of B)W.push(...W.map(x=>x^b));let hist={},bad={};let R=W.flatMap((w,i)=>pc(w)===12?[i]:[]);for(let t of R){let a=W[t],U=W.flatMap((w,i)=>i&&i!==t&&pc(w&~a)<7?[i]:[]);bad[t]=U;hist[U.length]=(hist[U.length]||0)+1}return {B,W,R,bad,hist}
}
const R=carrier(),t=R.R[0],B=R.bad[t],pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
if(t!==35||R.R.length!==496||B.length!==180||new Set(R.W).size!==2048)throw Error("carrier");
function mul(a,b){let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&32)a^=37}return x}
let O=new Set(),w=R.W[t];for(let a=1;a<32;a++)for(let b=0;b<32;b++){let y=0;for(let x=0;x<32;x++)if(w>>x&1)y|=1<<(mul(a,x)^b);O.add(y)}
if(O.size!==496||!R.R.every(i=>O.has(R.W[i])))throw Error("orbit");
let F=Array.from({length:2047},(_,i)=>i+1).filter(f=>!(pc(f&t)&1)),n=0,ok=0;
for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){let f=F[i],g=F[j];if((f^g)<=g)continue;n++;if(B.every(u=>pc(u&f)%2||pc(u&g)%2))ok++}
if(n!==174251||ok)throw Error("blocking-plane census");
```

## Fixed-name trades from symmetric 33-lane sources

The [Hardy census](https://github.com/eliottcassidy2000/math/blob/ae7055ca2686505a42f4e801068b45f76f23fb80/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md#six-erasures-the-next-transitive-minimum-is-33) gives six cyclic and 549 grid banks at 33. For each delete two columns, add one different nonzero column. Of the 293,040 deletion pairs, 57,042 pass the first filter (neither deletion pair removes two hits from a distance-seven constraint). The remaining deficient projections, at distance six, each impose v_i=0 and u·v=1 on the new column. Solving all affine constraints jointly finds no allowed new column in any case. Thus no fixed-name two-for-one trade from these 555 sources works, even though they satisfy all original named tests. Arbitrary rebasing is not included in this general statement. For the explicit cyclic source listed in Hardy's note I also checked all 528 deletion pairs with arbitrary rebasing: the maximum eligible rank is six.

Use Hardy's orbit enumeration cap 33, returning the two families of arrays of passing lane masks, then:

```js
function trade(all){
const pc=new Uint8Array(512);for(let i=1;i<512;i++)pc[i]=pc[i&(i-1)]^1;const P=Array.from({length:512},(_,i)=>Uint8Array.from({length:512},(_,u)=>pc[i&u]));let hist={},pass=0,tests=0,wit;for(let base of all.flat()){let R=[];for(let i=0;i<9;i++)for(let u=1;u<512;u++)if(!(u>>i&1)){let L=[];for(let j=0;j<33;j++)if(!(base[j]>>i&1)&&P[base[j]][u])L.push(j);if(L.length<=8)R.push({i,u,L,mask:L.reduce((m,j)=>m|(1n<<BigInt(j)),0n),d:L.length})}let bad=Array.from({length:33},()=>new Uint8Array(33));for(let x of R)if(x.d===7)for(let a of x.L)for(let b of x.L)bad[a][b]=1;for(let i=0;i<33;i++)for(let j=i+1;j<33;j++){tests++;if(bad[i][j])continue;pass++;let B=[],yes=true;for(let x of R){let a=+!!(x.mask&(1n<<BigInt(i)))+ +!!(x.mask&(1n<<BigInt(j)));if(x.d-a===6){for(let z of [1<<x.i,x.u|512]){for(let k=8;k>=0;k--)if(z>>k&1){if(B[k])z^=B[k];else{B[k]=z;z=0;break}}if(z){yes=false;break}}if(!yes)break}}if(!yes)continue;let K=B.filter(Boolean),used=new Set(base.filter((_,k)=>k!==i&&k!==j));for(let v=1;v<512;v++)if(!used.has(v)&&K.every(x=>P[x&511][v]===(x>>9))){wit={base,i,j,v,L:[...used,v]};return {tests,pass,wit}}}}return {tests,pass,wit}
}
let res=trade(all);if(res.tests!==293040||res.pass!==57042||res.wit)throw Error("trade replay");
```

The [Chan–Pak fixed short-fiber capacity](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md), [exception-repaired Mondrian ladder](https://github.com/eliottcassidy2000/math/blob/c19c9260e5178d199ef82169b0ed1d751acbcc0e/research/mondrian-perfect-squares-all-piece-counts-from-24.md) and [square-sum prime-port reconstruction](https://github.com/eliottcassidy2000/math/blob/3d36f65ec217fba685fdc91bfb717624e9d1c306/05-knowledge/results/squaresum_prime_ports_ferrers_65_20261209.md) distinguish total capacity from named routing and exact repair. Here the forbidden competitor set, rather than a ground distance or count alone, decides visibility of a named row.
