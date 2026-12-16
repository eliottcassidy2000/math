# Sharp prime ceiling versus number of reads for three live Pell digits

Keep the critical mod-41 and central mod-523 cells of the two actual length-32 square joins. The target is the first live digits at **523, 3137, 37643**, interpreted in that order, and optionally the branch. Equivalently, keep the three named exponent residues, since once the preceding cells and branch are known the successive lift maps are affine with unit slope. This uses [the single-prime three-digit result](https://github.com/eliottcassidy2000/math/blob/2425a3790db3d4772583cdc964bb3cedbe23404d/research/collatz-pell-three-live-digits-and-branch-one-prime.md). Read only raw seed residues at unshifted primes, excluding direct finer reads at the three target primes. The receivers have no faults.

| Budget (at most) | Least ceiling with branch given | Least ceiling including branch | One branch-inclusive bank |
|---|---:|---:|---|
| 1 | 2,593,879,074,907 | 4,940,722,047,439 | the published single-prime bank |
| 2 | 157,502,497 | 157,502,497 | 157502497 and 3162011 |
| 3 | 3,162,011 | 3,162,011 | 12553, 37643 and 3162011 |
| 4 or more | 752,861 | 752,861 | 3137, 37643, 225859 and 752861 |

The first row is the cited result, not a new scan. All upper banks after it use only residues modulo primes, not higher precision. Lower bounds for fixed banks also hold if each allowed non-target prime is given an arbitrary finite precision. No assertion is made here about the least worst-case adaptive read count.

## Why two reads have such a high ceiling

For a good prime let d be the order of U modulo sign. Its raw seed residue at precision a depends only on the exponent modulo d times a power of that prime, so the read can carry a target prime only when the target divides d. Keep the old marked actual rays: the two exponents in the source have common stride M=lcm(15472074946510848,168·29), coprime to all three targets. A factor absent from the combined phase periods can therefore be changed while all read residues stay fixed.

Below 157502497 no good prime carries the third target (37643) alongside either of the first two. Thus one of two readers must carry the first two together. The only eligible primes for that part below 157502497 are 3281303, 9843907, 32813021 and 134533381. Their square reads fold on both actual branch rays. At 157502497 the signed order is 13,125,208 and the branch-aware square read is unfolded on the original coarse cells. It reads both early digits. The other reader, 3162011, reads the third digit.

To see why a finite increase in precision or the other read cannot remove the earlier fold, use the signed-conjugation condition. On a branch e=e0 mod M, an eligible prime p has a reflection center c mod d if the conjugate coset meets that exponent ray. If the return has positive valuation lambda, the image of the return subgroup is exactly the congruence kernel starting at that valuation. To lift the *center*, rather than just the subgroup, one must check that c lifts through those pinned precisions. For the four earlier bundled primes the returns are regular (lambda=1, checked in the replay), so a unique center lift exists at every precision. Freeze the other read's phase period N. The equality x=y mod N and the reflection x+y=c mod the bundled period can be solved by choosing the common phase to be a midpoint at their overlapping odd factors; the powers of two already divide M in the relevant bundled periods, so the existing fold condition handles them. Neither 523 nor 3137 divides N. Choose the two exponent residues differently on these targets and satisfy the remaining congruences by CRT. They are actual seeds on the same branch, not just local Pell points: choose sufficiently large exponents on the two proven rays. Therefore two reads below the stated ceiling fail even with the branch supplied.

## Lower ceilings and the small branch-aware read

There is no two-target order below 3162011, since even twice the smallest pair product minus one is 3281301. Three reads at a smaller ceiling would have to use one for the third target. The only eligible third-target primes there are 225859, 752861 and 2032721. Each has a fold on an allowed coarse refinement. Their signed returns are regular. At 225859 the auxiliary period is trivial, at 752861 the relevant branch condition is parity, and at 2032721 the allowed e≡1 mod 3 makes the fold center 2 mod 3 compatible. The other two reads cannot see the third target, so freeze them by the same midpoint argument. The smallest full third-target read, 3162011, makes three possible. At 12553 the order of U is 6276 and the signed period is 3138. The two coarse branch rays differ mod 6, so sign cannot hide a branch change. The replay excludes the three possible reflected pairings as well. This small branch-aware first-digit reader removes the need for an extra separate branch report in the three-read bank.

With any number of reads below 752861, the only third-target carrier is 225859, whose reflected ambiguity can survive at arbitrary finite precision even against the entire smaller bank ([independent sharp cap](https://github.com/eliottcassidy2000/math/blob/3aae801e8c6b0f5436d6655c4349b2e39d3d4619/research/littlewood-collatz-pell-two-folded-relays-sharp-smaller-cap.md)). At 752861 the two third-target folds have different centers; its even signed period and even center also preserve parity, so the four-read bank gets the branch. No joint conjecture about arbitrary Collatz seeds follows.

The [October Lucas archive, P2](https://github.com/eliottcassidy2000/math/blob/2ea0220b4d248e855358a60af07ecea3489bceb8/05-knowledge/results/reciprocal_lucas_carriers_20261028/THEORY.md) likewise counts prime labels by their projective order, rather than by their size. The new optimization keeps two additional data: which target factors were bundled into one order, and whether the residual reflection acts on those factors. The local order condition is the quadratic-algebra mechanism behind [Voutier's §1 Lucas setup](https://arxiv.org/pdf/1211.3108); primitive divisibility alone does not remove a fold.

## Replay
```js

const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}
const prime=14755320499n,E=prime-1n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const assert=(x,m)=>{if(!x)throw Error(m);};
const q=1614721n;
for(let j=2n;j*j<=q;j++)assert(q%j!==0n,"factor prime");
assert(E%q===0n&&q*q>prime&&pow(2n,E,prime)===1n&&gcd(pow(2n,E/q,prime)-1n,prime)===1n,"prime certificate");
assert(E%9n!==0n&&E%3n===0n&&pw(E,prime).join()==="1,0"&&pw(E/3n,prime).join()!=="1,0","order divisible by 3");
const starts=[4920977179n,5666050279n,12298637428n,13043710528n];
const target=9n*60586259651158916n,states=new Set;
for(const j of starts){const [x,y]=mul(seed,pw(j,prime),prime);assert(j%3n===1n&&mod(x*x-target,prime)===0n,"marked odd phase");states.add([x,y].join());}
assert(states.size===4,"four roots");
const h=3n**21n,G=2n**32n+h,C=34809077711n;
function label(x,p){return mod(2n*(x*x*h+9n*(C+7n*G))*inv(27n*G,p),p);}
const w="00100011011011011111111111001011",v="00001011111111101111111100001011";
function five(B,p){
 const n=mod(B-5n,p),y=mod(3n*B*inv(2n,p)-7n,p),z=mod(9n*B*inv(4n,p)-10n,p);
 function rival(x,W){for(const b of W)x=mod(b==="0"?2n*x:(2n*x-1n)*inv(3n,p),p);return x;}
 return [n,y,z,rival(y,w),rival(z,v)];
}


const qs=[523n,3137n,37643n],A=2524175161315818904n,B=635751831121583125n,H=168n*29n,E0=15472074946510848n,M=H*E0/gcd(H,E0);
function pp(v,n,Q){let u=[1n,0n];for(;n;n>>=1n,v=mul(v,v,Q))if(n&1n)u=mul(u,v,Q);return u;}
function isprime(n){if(n<2n)return false;if(n%2n===0n)return n===2n;for(let d=3n;d*d<=n;d+=2n)if(n%d===0n)return false;return true;}
function ord(p,n){let v=n;for(let f=2n;f*f<=v;f++)if(v%f===0n){while(v%f===0n)v/=f;while(n%f===0n&&pw(n/f,p).join()==="1,0")n/=f;}if(v>1n)while(n%v===0n&&pw(n/v,p).join()==="1,0")n/=v;return n;}
function candidates(D,L){
 const o=[];for(let k=2n;k*D-1n<=L;k+=2n)for(const s of [-1n,1n]){
 const p=k*D+s;if(p>L||!isprime(p))continue;
 const eps=pow(6n,(p-1n)/2n,p)===1n?1n:-1n;const n=p-eps;
 if(n%D)continue;
 const N=ord(p,n);if(N%D)continue;
 const d=N/gcd(N,2n), g=gcd(d,M), h=d/g;
 const r=mul(seed,seed,p).map(x=>x*inv(30n,p)%p);
 const refl=[2n*A,2n*B,A+B].map(s=>pp(mul(r,pw(mod(s,d),p),p),2n*h,p).join()==="1,0");
 const swap=(A-B)%g===0n; o.push([p,N,d,g,refl,swap]);
 }return o;
}

const pair=candidates(qs[0]*qs[1],157502497n);
assert(pair.map(x=>String(x[0])).join()==="3281303,9843907,32813021,134533381,157502497","pair list");
assert(pair.slice(0,-1).every(x=>x[4][0]&&x[4][1]),"each smaller bundled prime folds both branches");
assert(pair.at(-1)[4].every(x=>!x)&&!pair.at(-1)[5],"two-digit branch-aware upper");
assert(candidates(qs[0]*qs[2],157502497n).length===0&&candidates(qs[1]*qs[2],157502497n).length===0,"no overlapping pair covers");
assert(candidates(qs[2],3162011n).map(x=>String(x[0])).join()==="225859,752861,2032721,3162011","single third-digit list");
const old=candidates(qs[0],12553n);
assert(old.at(-1)[0]===12553n&&old.at(-1)[4].every(x=>!x)&&!old.at(-1)[5],"small branch-aware first-digit read");
assert(M%32n===0n&&gcd(M,qs.reduce((a,b)=>a*b))===1n,"phase lower bounds");

for(const Q of [3281303n,9843907n,32813021n,134533381n,225859n,752861n,2032721n]){
 const N=ord(Q,Q-(pow(6n,(Q-1n)/2n,Q)===1n?1n:-1n));
 const d=N/gcd(N,2n);
 assert(pw(d,Q*Q)[1]%Q===0n&&pw(d,Q*Q)[1]!==0n,"regular signed return");
}
```

## Exact payload of the two-read bank

The two raw addresses can be compressed without increasing the ceiling. The 157502497 reader needs exactly **3,281,302 symbols** (22 fixed bits), and the 3162011 reader exactly **37,643 symbols** (16 fixed bits). The first is precisely the branch and the two early target phases: its signed period is 8·523·3137, and e mod 8 is fixed by branch, with no other factor left. The second is precisely the third phase: its period is 3·7·37643 and e mod 3 and 7 are fixed on the marked cell, the same on both branches. The proof of the upper bounds gives explicit rank encodings by these reconstructed tuples. There is no need to send the original 28-bit and 22-bit residues. Conversely all combinations of the two encoded payloads occur on the actual rays by CRT. Therefore if one encoder identifies two of its symbols, hold the other payload fixed and the two genuine seeds collide. This applies also if the second encoder sees the first encoded reply; it cannot invent information about the independent coordinates the first reply discarded. Thus the fixed total **38 bits** is sharp for this named two-prime bank. A joint encoder with access to both addresses could instead use 37 bits; that changes the model.
