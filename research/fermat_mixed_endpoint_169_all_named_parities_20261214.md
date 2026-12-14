# All named distance parities still admit the 169-slot Fermat occupancy

The [169-slot integer occupancy](https://github.com/eliottcassidy2000/math/blob/4171bba8af05a7f0871903f1a78847564fdab84e/research/fermat_mixed_endpoint_orbit_relaxation_exact_169_20261214.md) survives a stronger relaxation. Keep exact integer orbit counts, impose the distance range at every named pair, and require all distance and count parities to come from one shared vector of physical slot bits. In this relaxation the integer named distances and occupancies need only agree modulo two with the sums from that vector; their exact orbit-sum equations still hold. This is not a physical 169-slot bank. The [two-trace saturated lattice](https://github.com/eliottcassidy2000/math/blob/3eb17da4f5042afecbb9ed4939aad37fde8f4d51/research/fermat_mixed_endpoint_two_tight_orbits_saturated_lattice_erdos_20261214.md) allows every modulus but only on two traces; this result uses one modulus on all six rectangles simultaneously, applying the archive's [cut-parity dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/2c1a6109d9763d242b3309514b338bb333469b2c/abstract-concepts/fermat-phase-quotient/cut-parity-coboundary-price.md).

## Certificate

Write each phase as i=a+12t. Start the phase bit at `[a mod 4 < 2] XOR (a mod 2)` and flip exactly phases **8, 11, 244, 247**. Every opposite-residue edge has odd baseline. For the two tight 105-translate traces, exactly one translated pair now has even parity, paying the entire unit of slack. Every other opposite trace has at least five units of slack.

For each of the 5,670 pair orbits, let S be the orbit sum, D its floor (45 or 81), and m the number of translated pairs whose marked XOR differs from D modulo two. Since both D and 169 are odd, the feasible integer totals with those parities are exactly the arithmetic progression from 105D+m to 105·169−m in steps of two. The replay places S in that progression for every orbit. The distances are assigned in the relaxation, not necessarily realized by one physical bank.

The shared mark isn't arbitrary. The exact GF(2) column test shows that it lies in the affine image of the optional slots **with all 24 optional occupancy parities prescribed**, after subtracting the 21 mandatory slots. Thus even the combined phase-parity image cannot reject the integer occupancy on its own.

## Cyclotomic compression

Fold the 105 translation positions to d positions by XOR over congruence classes, for d dividing 105. The physical masks rotate cyclically, as checked below. In characteristic two the fold maps split by exact multiplicative orders since x^105−1 is squarefree. Relative to output dimension 12d+24 the codimensions for d=1,3,5,7,15,21,35,105 are 12,14,12,18,14,32,18,32. Twelve are the class-sum identities at order 1. The remaining twenty occur at exact orders 3, 7, and 21, in dimensions 2, 6, and 12 respectively. In particular every additional parity check is already visible in the 105→21 fold. The occupancy variables carry only order 1.

## Exact replay

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}

const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];

const p=2521,S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
const U=Array.from({length:1260},(_,i)=>bits(p,1260,i+8,S)),get=(a,k)=>a[k>>5]>>>(k&31)&1;
const g=sqpow(4,12,p),seen=new Uint8Array(p),orbs=[];
for(let k=1;k<p;k++)if(!seen[k]){let j=k,o=[];do{seen[j]=1;o.push(j);j=j*g%p;}while(j!==k);orbs.push(o);}
const counts=[3,8,1,7,6,9,9,3,3,8,7,4,6,9,4,9,6,9,7,6,4,7,6,7],req=81*105;
const fs=A.reduce((z,k)=>(z.add(k),z),new Set), base=orbs.map(o=>o.filter(k=>fs.has(k)).length);
for(let i=0;i<1260;i++)for(let k=0;k<p;k++)if(get(U[(i+12)%1260],k)!==get(U[i],g*k%p))throw Error("phase registration");
const ids=new Map(orbs.flatMap((o,i)=>o.map(k=>[k,i])));
function chart(d){
 const n=12*d, B=[];let rank=0;
 function col(k){let v=0n;for(let i=0;i<1260;i++)if(get(U[i],k))v^=1n<<BigInt(i%n);return v;}
 function red(v,put){for(let i=n+23;i>=0&&v;i--)if((v>>BigInt(i))&1n){if(B[i])v^=B[i];else if(put){B[i]=v;rank++;return 0n;}}return v;}
 for(let k=1;k<p;k++)if(!fs.has(k))red(col(k)|(1n<<BigInt(n+ids.get(k))),true);
 let rhs=A.reduce((v,k)=>v^col(k),0n);
 for(let j=0;j<24;j++)if(counts[j]&1)rhs^=1n<<BigInt(n+j);
 const E=new Set([244,247,8,11]);
 function mark(i){const a=i%12;return Number(a%4<2)^(a%2)^Number(E.has(i));}
 for(let i=0;i<1260;i++)if(mark(i))rhs^=1n<<BigInt(i%n);
 return [rank,red(rhs,false),mark];
}
const wanted=[24,46,72,90,190,244,426,1252];
const ds=[1,3,5,7,15,21,35,105],rs=ds.map(chart);
if(rs.some(([n,r],i)=>n!==wanted[i]||r!==0n))throw Error("rank or affine membership");
const mark=rs[7][2]; let tight=[],num=0;
for(let a=0;a<12;a++)for(let b=a+1;b<12;b++)if((b-a)%4)for(let h=0;h<105;h++){
 let s=0,m=0,opp=(b-a)%4===2,d=opp?81:45;
 for(let j=0;j<24;j++)for(const k of orbs[j])s+=(base[j]+counts[j])*(get(U[a],k)^get(U[b+12*h],k));
 for(let t=0;t<105;t++)m+=((mark(a+12*t)^mark(b+12*((t+h)%105)))^(d&1));
 const slack=s-105*d;
 if(m>slack||s>105*169-m||(m^slack)&1)throw Error(JSON.stringify({a,b,h,m,slack}));
 if(opp&&slack<=1)tight.push([a,b,h,slack,m]);num++;
}
if(num!==5670||JSON.stringify(tight)!=='[[4,6,48,1,1],[5,11,96,1,1]]')throw Error('named orbit census');
```
