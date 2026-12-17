# An arbitrary finite dyadic history still does not split the two 14-odd Pell families below 11

For the [14-odd/22-step repairs](https://github.com/eliottcassidy2000/math/blob/5ff140cacc2fe7f88287e5df25cc55dc75a289ef/research/collatz-fourteen-odd-marked-reflection-and-sharp-mod11-read.md), compare the two genuine Pell families A and B, **not** the two cooling lengths. Keeping any finite dyadic precision of the chord root, or all observed words of any finite length on the named trajectories, does not lower the first odd modulus 11 that separates A from B. One can still keep the complete joint odd bank modulo 315: it has the same law on both families, independently of the dyadic observation. The odd bank can include all vertices of the named repair and any finite forward continuation whose parity words were recorded. This is a result on these particular repairs, not a general Collatz statement.

## Exact small-odd factor

In the order seed, landing, square rival, even parent, odd parent, each of A and B has the following conditional distribution modulo 315, **on each marked exponent parity separately**:

```
(278,137,9,274,301)      3/9
(278,137,79,274,301)     2/9
(278,137,184,274,301)    2/9
(278,137,289,274,301)    2/9
```

The marked state modulo the integer precision needed for this read repeats after 18 phases. The replay counts both halves, rather than pooling them. This distinction matters: a joint table that agrees after pooling need not agree after exact dyadic conditioning. Modulo 11 the two different frozen tuples from the cited source persist at every phase, so the seed still separates both families.

## Factorization with an arbitrary dyadic history

Let c=X/2048 be the chord root and write the marked stride as U=A+B√d in the respective norm equation. Its coefficients satisfy v₂(B)=11, v₂(A−1)=21, and the marked starters have Y odd. These congruences are in the replay. For a stride difference j, binomial expansion for odd j and doubling give v₂(B_j)=11+v₂(j); the norm-one identity gives v₂(A_j−1)=21+2v₂(j) since d is odd. Subtract the chord roots using X'=A_j X+d B_j Y. The term involving B_j dominates, and division by 2048 shows

```
v₂(c(h+j)−c(h))=v₂(j).
```

So any specified root class modulo 2^b fixes exactly one exponent class modulo 2^b on each ray. For b≥1 this fixes exponent parity, and nothing in the mod-9 factor of the exponent phase. CRT leaves the nine possible phase addresses of that parity uniformly represented. The four probabilities in the table therefore do not change, for any b, and every compatible address is represented by arbitrarily large positive exponents. This proves equality on each exact dyadic cell and hence after one merges any cells with the same observed finite parity words.

Both Pell families use the same equation, and all their unsigned initial heights are rational affine functions of c² with odd denominators: the seed formula is n=2^14(4c²+5)/4848505−1; the landing is c²−n; the rival square is determined by the norm equation after dividing Y by 9. Thus agreement at high enough finite dyadic chord-root precision gives agreement in any desired finite parity prefixes and residues on those heights and on their continuations. One forward transition computes (3v+1)/2 or v/2 using its prescribed bit; since 2 is invertible mod 315, the full odd-residue repair and its observed continuation are also deterministic from the five entries and their parity words. The two 22-step paths start at the rival and run *forward*, so no division by 3 is needed to transport intermediate residues. Reflection of the marked partners transports the same assertion without identifying the two positive integer heights.

This uses the [same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) and the [shared-root phase archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md): compare full tables after restricting the same address, not unrelated marginals. The [two-sided odd-table splice](https://github.com/eliottcassidy2000/math/blob/6ea08b352fbc58bff19fb41dc7b2075c5b470c40/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md) suggests keeping actual incoming parent values, and the [Gilbreath folded observation audit](https://github.com/eliottcassidy2000/math/blob/7955d87e54c8dcf3ddebe9cad34d36644bc95089/research/fermat-gilbreath-width-thirteen-sharp-fold-depth-under-noisy-comparisons.md) suggests comparing what a refinement adds. Here every finite dyadic refinement leaves the small odd family test unchanged. This does not transport first-drop inequalities involving actual integer heights between two positive rays.

## Exact replay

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

function readings(B,k,m){
 const n=2n*m,D=4848505n,g=part(D,n),H=n*g,a=part(2048n,H),b=part(9n,m),M=lcm(H*a,m*b);
 const S=mul(B,power(k,M),M),U=power(9216,M),iv=inv(2048n/a,H),iw=inv(9n/b,m),id=inv(D/g,n);
 const outs=[];let z=S;
 do {
  const c=mod(z[0]/a*iv,H),r=mod(z[1]/b*iw,m),u=mod((4n*c*c+5n)/g*id,n);
  const x=mod(16384n*u-1n,m),y=mod(c*c-x,m),v=mod(r*r,m);
  const row=[x,y,v,mod(2n*y,m),mod((3n**13n*u-1n)/2n,m)];
  outs.push(row.join(","));
  z=mul(z,U,M);
 } while(z.some((x,i)=>x!==S[i]));
 return outs;
}
const expected=[9,79,184,289].map((z,i)=>[[278,137,z,274,301].join(","),i===0?3:2]).sort();
for(const [R,h,mark11] of [[A0,2684,"8,1,5,2,4"],[B0,3057,"3,0,4,0,7"]]){
 const L=readings(R,h,315n);
 if(L.length!==18||!readings(R,h,11n).every(x=>x===mark11))throw Error("modulus");
 for(let p=0;p<2;p++){const B=new Map;for(let i=p;i<18;i+=2)B.set(L[i],1+(B.get(L[i])||0));
 if(JSON.stringify([...B].sort())!==JSON.stringify(expected))throw Error("parity-conditioned counts");}
 const M=1n<<32n,U=power(9216,M),S=mul(R,power(h,M),M);
 if(U[1]%4096n!==2048n||(U[0]-1n)%(1n<<21n)!==0n||(U[0]-1n)%(1n<<22n)===0n||S[1]%2n!==1n||S[0]%2048n!==0n)throw Error("dyadic isometry");
}

```

## The fresh incoming parent is never itself square

This is a different square mark from the square rival 22 steps upstream. For the *named one-step odd predecessor* P=(2y−1)/3, the dyadic screen is immediate: 3^14 and 4848505 are both 25 mod 32, hence y≡c²+1 mod 8. When c is even, P≡3 mod 4 excludes a square. When c is odd, P≡1 mod 8, so every two-adic precision passes. For these odd-c (three-halving) lifts, the remaining sharp veto is **13 on family A and 11 on family B**. Applying the same modular cycle replay gives P≡11 mod 13 on A and P≡7 mod 11 on B, both nonsquares. The earlier table gives P≡301 mod 315, which is a square modulo 315; A also has P≡4 mod 11. Combining with the dyadic square at 8 proves that, on the odd-c lifts, all moduli smaller than the stated veto pass simultaneously. The reflected partners agree because the incoming parents themselves are unchanged. This does not veto the existing 22-step square rival, nor does it generalize to other landings.

To check the one-step vetoes, append to the main replay:

```js
const parent=(R,h,m)=>[...new Set(readings(R,h,m).map(x=>x.split(",").at(-1)))].join();
if(parent(A0,2684,13n)!=="11" || parent(B0,3057,11n)!=="7")throw Error("odd veto");
if(3n**14n%32n!==25n || 4848505n%32n!==25n)throw Error("dyadic gate");
for(const [x,m] of [[301,315],[4,11]])if(!Array.from({length:m},(_,i)=>i).some(i=>i*i%m===x))throw Error("smaller bank");
```
