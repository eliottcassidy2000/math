# The 59:26 prefix works at every eighth-power tiling prime

**PROVED**, with exact finite replay. This shrinks the [424:295 fixed-ratio prefix and its p>19,764 cutoff](https://github.com/eliottcassidy2000/math/blob/18f3231196e3607721fec240ae7050d16fd73e84/research/gilbreath-fixed-ratio-uniform-exact-eighth-power-wheel-minimum.md). Keep the same width-eight alternating/full prefix. The primitive ratio **C:K=59:26** gives an exact minimum of **(p−1)/8−1 full continuations at every eighth-power tiling prime**, including 17, with a single fixed physical prefix. These are synthetic wheels.

## A collision forced by the odd classes

The middle full mark is F=189. Relative to the seam, the magnitudes of the eight additional addresses are 8F+jC+floor(j/2)K (1≤j≤8). The fourth and third are 1800 and 1715. Their ratio is 2³3²5/7³.

Write a,b,u,v for the eighth-power character exponents of 2,3,5,7. On an eighth-power tiling prime, 2 is quadratic-residue by p=1 mod 8; the four powers 1,2,4,8 are distinct in the symbol, so a=2 or 6. The other four exponents b,u,a+b,v are exactly the odd classes. Therefore a+2b+u+v=0 mod 8, and the ratio has exponent
```
3a+2b+u−3v = 2a−4v = 0 mod 8.
```
When the 17 prefix positions are distinct, an (n−2)-arm cover (n=(p−1)/8) would have to avoid all prefix positions and supply n−2 residues of each nonzero color. The prefix would then have exactly two positions of each color, one from the original full tile and one from the eight additional positions. The two equal colors forbid this. Dropping the original full tile from a disjoint tiling supplies n−1 arms, as in the pinned source. Since the eight extra positions are not another full tile, each remaining arm has a private hole.

## No prime cutoff is needed

The only primes equal to 1 mod 8 dividing a positive difference of two primitive prefix positions are 17,41,137,313,457,1193,1481. Only 17 is a tiling prime. There the primitive prefix covers 11 residues, missing 1,3,5,9,11,13. A single mark of primitive residue 2 supplies all six, so the exact minimum is 1=(17−1)/8−1. Its singleton-free proper subfamily is just the admissible prefix.

The positive differences were computed before scaling, which avoids introducing unnecessary exceptional primes. The least common scale making this particular prefix admissible at every wheel is S=2·5·11·13=1430: the primitive prefix fills exactly these wheels, among primes at most 17. No bigger prime can fill there. Take C=59S,K=26S once and for all. At a selected tiling prime p, S is invertible and so is K. To realize the desired full marks, choose t≡2 mod 3 and enforce the required mark mod p in primitive units. For every other relevant prime where K is a unit, enforce mark zero by CRT. Every prime dividing K already divides S and is stationary; modulo 3 the chosen phase is admissible. Lift each letter to make its mark exceed 2F in physical units, and check the first hit C<3K, which is invariant under scaling. Primes larger than the address bank cannot fill; hence this gives a single target wheel and all proper subfamilies are admissible at every wheel.

## Minimality within the forced-smooth-collision test

Among coprime positive ratios with C<3K and C≡K≠0 mod 3, 59:26 uniquely minimizes both the primitive full mark F and the primitive total span **2,088** *within this test*: two extra addresses have identical factors away from 2,3,5,7 and their symbols agree on every algebraically eligible exponent tuple (a even and the eight labels distinct). This does not exclude a smaller ratio found by another obstruction, or one exploiting further arithmetic constraints on the tuples. The span exclusion only needs F≤261 since span exceeds 8F.

```js
function scan(W,max){
let S=[];for(let r=1;r<=16*max;r++){let x=r,ex=[];for(let p of [2,3,5,7]){let i=0;while(x%p===0){i++;x/=p;}ex.push(i);}S[r]=[x,...W.map(w=>w.reduce((z,v,i)=>z+v*ex[i],0)%8)].join();}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let R=[];for(let F=6;F<=max;F++)for(let K=(F>>3)+1;5*K<F;K++){let C=F-5*K;if(gcd(C,K)>1||C%3===0||C%3!==K%3)continue;
let arr=[];for(let j=1;j<=8;j++)arr.push(8*F+j*C+Math.floor(j/2)*K);
let hits=[];for(let j=0;j<8;j++)for(let k=0;k<j;k++)if(S[arr[j]]===S[arr[k]])hits.push([j+1,k+1,arr[j],arr[k]]);
if(hits.length)R.push({C,K,F,cap:arr[7],hits});}
return R;}
const W=[];
for(const a of [2,6])for(let b=0;b<8;b++)for(let u=0;u<8;u++)for(let v=0;v<8;v++)
 if(new Set([0,a,b,2*a,u,a+b,v,3*a].map(x=>x%8)).size===8)W.push([a,b,u,v]);
if(W.length!==16)throw Error("symbol list");
const R=scan(W,261);
if(JSON.stringify(R)!=='[{"C":59,"K":26,"F":189,"cap":2088,"hits":[[4,3,1800,1715]]}]')throw Error(R);
const C=59,K=26,F=189,X=[0];
for(let i=0;i<16;i++)X.push(X.at(-1)+(i<8?C+(i%2?0:K):F));
function primes(x){let a=[];for(let d=2;d*d<=x;d++)if(x%d===0){a.push(d);while(x%d===0)x/=d;}if(x>1)a.push(x);return a;}
const P=[...new Set(X.flatMap(x=>X.filter(y=>y>x).flatMap(y=>primes(y-x))))].filter(p=>p%8===1).sort((a,b)=>a-b);
const pow=(a,k,p)=>{let v=1;for(;k;k>>=1,a=a*a%p)if(k&1)v=v*a%p;return v;};
if(P.join()!=="17,41,137,313,457,1193,1481")throw Error(P);
if(P.filter(p=>new Set(Array.from({length:8},(_,i)=>pow(i+1,(p-1)/8,p))).size===8).join()!=="17")throw Error("exceptions");
const size=p=>new Set(X.map(x=>x%p)).size;
if([2,3,5,7,11,13,17].filter(p=>size(p)===p).join()!=="2,5,11,13")throw Error("scale");
if(size(17)!==11||new Set([...X,...Array.from({length:8},(_,i)=>2088+2*(i+1))].map(x=>x%17)).size!==17)throw Error("p=17");
```
