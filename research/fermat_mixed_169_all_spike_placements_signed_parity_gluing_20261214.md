# All 11,025 tight-spike placements survive the shared parity lift

Fix the [169-slot orbit-count profile](https://github.com/eliottcassidy2000/math/blob/4171bba8af05a7f0871903f1a78847564fdab84e/research/fermat_mixed_endpoint_orbit_relaxation_exact_169_20261214.md) at the mixed Fermat quotient ceiling, with two named opposite-residue traces based at (4,582) and (5,1163) and shifted simultaneously by 12. Each trace requires distances 81 at 104 translates and 82 at one.

**Every ordered choice of the two spike positions** is simultaneously compatible with the entire named parity board, with the exact 24 occupancies, and with an integer signed lift of the two trace vectors. This is stronger than existence of one common parity pattern, or signed lifts of the traces alone. It is still **not** a 0–1 bank and does not lift the distances on the other traces.

## The four independently movable parity marks

On each of the twelve phase classes mod 12 take baseline parity `floor((i mod 4)/2) XOR [i even]`. Opposite residues have opposite baselines. Add one bit flip in each of classes **4, 7, 8, 11 modulo 12**, at arbitrary positions among their 105 phases. Only the class-4 flip affects the first named trace; only the class-11 flip affects the second, with the endpoint's fixed phase shift absorbed into its translate index. Hence the spikes are independently movable.

The optional-slot matrix over F₂ records 24 orbit counts and all 1,260 phase bits. Its exact rank is 1,252. The replay reduces a unit bit at each phase to a 32-bit syndrome. For each of the four flip classes, the syndrome of a unit flip is independent of its position. The sum of the four class syndromes is exactly the target discrepancy of the baseline and the marked bank with the requested optional occupancies. This proves simultaneous parity compatibility for every placement via one common optional coefficient vector modulo 2. Other opposite-residue trace orbits have at least five aggregate spare separations and the four-flip pattern has at most two even-distance pairs in each such orbit. Adjacent orbits have at least 3,639 spare separations, against at most 105 parity debits. Under exact occupancy parity the surplus and the even-pair debit have the same parity, so any residual budget in this relaxation can be allocated in units of two.

## Why the two exact traces can be added back without changing any parity

Take a 0–1 representative x of that optional coefficient solution modulo 2, without requiring it meets the requested integer occupancies. Let A be the occupancy-and-two-trace map with the two redundant coordinates removed. The target y has the same parity as Ax: occupancies were included, and the two distances modulo 2 are determined by the prescribed phase bits. Thus `(y-Ax)/2` is integral. The [exact saturated-lattice certificate](https://github.com/eliottcassidy2000/math/blob/3eb17da4f5042afecbb9ed4939aad37fde8f4d51/research/fermat_mixed_endpoint_two_tight_orbits_saturated_lattice_erdos_20261214.md) supplies an integer z with `Az=(y-Ax)/2`. Therefore `x+2z` has the exact occupancies and both exact trace vectors while retaining *every* phase parity. This narrows the remaining obstruction to the physical coefficient bounds or to joint quantitative distances outside those two traces. The starting all-named parity insight is independently documented [here](https://github.com/eliottcassidy2000/math/blob/673dc0623fd35bf91533ec50d493c243770e5550/research/fermat_mixed_endpoint_169_all_named_parities_20261214.md).

## Exact JavaScript parity replay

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
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}




const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];

const K=[3,7,24,26,31,35,41,42,63,74,75,79,90,98,99,112,113,116,119,143,145,149,151,166,182,190,197,199,201,208,215,217,244,262,263,265,282,290,301,315,317,370,380,394,398,408,409,429,439,453,455,466,473,478,512,513,528,561,570,592,630,635,647,654,672,681,687,689,704,706,723,724,728,736,754,761,768,773,776,778,786,793,802,813,824,848,892,894,895,903,911,920,926,943,958,961,1017,1046,1053,1070,1092,1100,1103,1123,1131,1164,1194,1199,1210,1211,1219,1220,1225,1237,1242,1252,1259,1270,1287,1293,1307,1336,1347,1356,1366,1372,1378,1379,1395,1407,1425,1477,1482,1484,1485,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1773,1777,1786,1794,1798,1803,1815,1824,1825,1846,1884,1898,1906,1914,1921,1956,1958,1988,2037,2051,2066,2072,2073,2079,2096,2103,2109,2131,2132,2144,2151,2157,2193,2199,2219,2226,2228,2233,2255,2259,2268,2269,2270,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2435,2480,2491,2493,2501,2513];
const L=[[4,170,45497],[1,1139,57730],[4,1202,116950],[0,430,16780],[0,746,60896],[9,179,3996],[1,487,171867],[5,1163,14406],[5,611,218841],[0,174,65162],[1,271,127883],[8,1058,64317],[4,1070,181144],[0,458,112705],[1,1239,9027],[1,19,142747],[0,1082,171382],[8,470,98310],[4,242,12418],[5,987,78592],[0,918,360],[8,450,113858],[0,594,191364]],H=[[9,283,30087],[1,19,243376],[4,934,29591],[4,582,30524],[4,1070,51419],[8,450,8884],[0,174,68366],[0,594,161305],[8,1058,241035],[9,179,33536],[0,1082,83373],[0,746,124217],[5,987,75871],[4,1202,139622],[0,430,4247],[1,195,6042],[1,1139,89342],[1,487,53373],[1,271,20848],[0,918,190005],[5,611,160921],[4,966,218511],[4,806,5009]];
const p=2521,S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
const U=Array.from({length:1260},(_,i)=>bits(p,1260,i+8,S)),get=(a,k)=>a[k>>5]>>>(k&31)&1;
const g=sqpow(4,12,p),seen=new Uint8Array(p),orbs=[];
for(let k=1;k<p;k++)if(!seen[k]){let j=k,o=[];do{seen[j]=1;o.push(j);j=j*g%p;}while(j!==k);orbs.push(o);}
const counts=[3,8,1,7,6,9,9,3,3,8,7,4,6,9,4,9,6,9,7,6,4,7,6,7],req=81*105;
const fs=A.reduce((z,k)=>(z.add(k),z),new Set), base=orbs.map(o=>o.filter(k=>fs.has(k)).length);

const F=1284,idx=new Uint8Array(p);orbs.forEach((o,i)=>{for(const k of o)idx[k]=i;});
const basis=Array(F).fill(0n),selected=[], masks=Array(p).fill(0n), allsum=Array(12).fill(0);
for(let k=1;k<p;k++)if(!fs.has(k)){
 let z=1n<<BigInt(idx[k]);for(let i=0;i<1260;i++)if(get(U[i],k))z|=1n<<BigInt(24+i);
 masks[k]=z;for(let i=F-1;i>=0&&z;i--){if(!(z>>BigInt(i)&1n))continue;if(basis[i])z^=basis[i];else{basis[i]=z;selected.push(k);break;}}
}
const classPar=Array(12).fill(0);
for(let r=0;r<12;r++){for(const k of A)for(let t=0;t<105;t++)classPar[r]^=get(U[r+12*t],k);
 for(let j=0;j<24;j++)if(counts[j]%2)for(let t=0;t<105;t++)classPar[r]^=get(U[r+12*t],orbs[j][0]);}

const Sg=new Uint32Array(F);let rnk=0;
for(let i=0;i<F;i++){
 const v=basis[i];if(!v){Sg[i]=1<<rnk++;continue;}
 let t=v^(1n<<BigInt(i)), h=0;while(t){const j=t.toString(2).length-1;h^=Sg[j];t^=1n<<BigInt(j);}Sg[i]=h;
}


function assert(t){if(!t)throw Error("certificate");}
assert(rnk===32&&selected.length===1252);
const flip=[4,7,8,11], baseBit=i=>((i>>>1)&1)^(1-(i&1));
let target=0;
for(let j=0;j<24;j++)if(counts[j]&1)target^=Sg[j];
for(let i=0;i<1260;i++){let q=baseBit(i);for(const k of A)q^=get(U[i],k);if(q)target^=Sg[24+i];}
const s=flip.map(r=>Sg[24+r]);assert(s.reduce((a,b)=>a^b,0)===target);
for(let i=0;i<4;i++)for(let t=0;t<105;t++)assert(Sg[24+flip[i]+12*t]===s[i]);
const special=new Set(["4,582","6,688","5,1163","11,113"]);
const lo=[Infinity,Infinity];
let parityAudit=0;
for(let i=0;i<12;i++)for(let j=0;j<1260;j++)if(i%4!==j%4){
 let d=0;for(let t=0;t<24;t++){let w=0;for(const k of orbs[t])w+=get(U[i],k)^get(U[j],k);d+=w*(base[t]+counts[t]);}
 const rev=[j%12,((i-j+j%12)%1260+1260)%1260].join();
 const key=i+','+j, isTight=special.has(key)||special.has(rev);
 if((i-j+1260)%4===2){if(!isTight)lo[0]=Math.min(lo[0],d-8505);else{assert(d===8506);parityAudit++;}}
 else lo[1]=Math.min(lo[1],d-4725);
}
assert(lo[0]===5&&lo[1]===3639&&parityAudit===4);
return {rank:selected.length,corank:rnk,flip,lo,parityAudit,spikePairs:105*105};
```
