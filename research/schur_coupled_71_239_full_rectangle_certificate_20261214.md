# All powers in the coupled 71–239 Schur clock

The exact three- or four-hop optimum at terminal gcd g=71^a 239^b is (m+1)/2−ceil(O/6), where O=2a+2b+28ab. This includes unequal exponents and is a finite orbit-packing result, not a global arithmetic conclusion.

The [relative-phase absorber](https://github.com/eliottcassidy2000/abstract-structures/blob/9d2cd1e319eb6b3056e6b3e022b0b5922adc8fa9/matrix-tournament/index-two-prime-relative-phase-absorber.md) treats one exponent congruent to 1 mod 3. Apply it also with the primes exchanged: their unit orders 35 and 119 grow immediately and have gcd 7, and neither prime divides the other's order at any height. They both have index two. Thus there are two pure orbits per level and 2·2·7 mixed orbits for each pair of positive levels. We do not replace the relative phase by the Cartesian product of two independent clocks. For this pair the shared stabilization depth from [arbitrary-support strips](https://github.com/eliottcassidy2000/math/commit/65338dc8fb711e5d4be4e2e502106f2bf8d331ec) is one in both coordinates. Remove triples of levels to leave both exponents between zero and two. Both axes follow from the index-two reserve move, and when either exponent is one the absorber applies. Only the (2,2) corner remained.

## Literal certificate at 287946961

The 40 rows below are actual congruences x+y=z and use all 120 nonzero doubling orbits exactly once. This replay constructs only two local log tables, of sizes 5041 and 57121, rather than scanning the full modulus. At additive levels i,j their lengths are h_i,k_j. After removing the two independent sign bits, simultaneous doubling adds 1 to both local phases. For two nonzero coordinates the only invariant is the difference modulo gcd(h_i,k_j)=7: CRT on exponents says two local choices are the same global orbit precisely when the two required phase shifts agree mod 7. A zero coordinate contributes neither sign nor phase. The replay checks against all compiled labels, not just pairwise distinct integer representatives.

```js

const mod=(x,n)=>(x%n+n)%n;
const inv=(a,n)=>{for(let x=1;x<n;x++)if(a*x%n===1)return x;throw Error("inv");};
function local(p){
  const out=[null];for(let i=1;i<=2;i++){
   const n=p**i, logs=new Int32Array(n).fill(-1); let h=0;
   for(let x=1;logs[x]===-1;x=x*2%n)logs[x]=h++;
   for(let x=1,j=0;j<h;j++,x=x*2%n)logs[n-x]=h+j;
   if(2*h!==n-n/p)throw Error("index");
   out.push({n,h,logs});
  }return out;
}
const ps=local(71),qs=local(239),P=71**2,Q=239**2,N=P*Q,ip=inv(P%Q,Q);
function label(x,y){
 let i=x===0?0:x%71===0?1:2,j=y===0?0:y%239===0?1:2;
 if(i+j===0)return "";
 let a=i?ps[i].logs[x/71**(2-i)]:0,b=j?qs[j].logs[y/239**(2-j)]:0,sa=i?Math.floor(a/ps[i].h):0,sb=j?Math.floor(b/qs[j].h):0;
 return [i,j,sa,sb,i&&j?mod((b%qs[j].h)-(a%ps[i].h),7):0].join("");
}
function crt(x,y){return x+P*mod(ip*(y-x),Q);}
const reps=[];
for(let i=0;i<=2;i++)for(let j=0;j<=2;j++)for(let a=0;a<(i?2:1);a++)for(let b=0;b<(j?2:1);b++)for(let k=0;k<(i&&j?7:1);k++)if(i+j)reps.push(label(i?mod((a?-1:1)*71**(2-i),P):0,j?mod((b?-1:1)*2**k*239**(2-j),Q):0));
const id=new Map(reps.map((s,i)=>[s,i]));if(id.size!==120)throw Error(id.size);

const rows=[
 [226841592,106310785,45205416],
 [222600537,193039344,127692920],
 [181653145,165804099,59510283],
 [100159629,65500340,165659969],
 [167935740,135056271,15045050],
 [122284578,14135177,136419755],
 [229030593,230585777,171669409],
 [267061707,179243547,158358293],
 [245066298,279835779,236955116],
 [55285002,210687104,265972106],
 [10935923,217864991,228800914],
 [92260453,72003017,164263470],
 [257911831,179718679,149683549],
 [39727297,42982477,82709774],
 [285377400,225501041,222931480],
 [58475174,175223243,233698417],
 [190535580,56930995,247466575],
 [234527832,70285598,16866469],
 [101876906,106073219,207950125],
 [168574519,4055591,172630110],
 [222887815,188078182,123019036],
 [79932116,3614397,83546513],
 [46357874,258200599,16611512],
 [30574233,231896366,262470599],
 [184118413,104417002,588454],
 [169577786,245932427,127563252],
 [163166714,107262327,270429041],
 [114300405,48025181,162325586],
 [203954952,211081651,127089642],
 [251379483,255616827,219049349],
 [114584841,163979812,278564653],
 [186365986,74951934,261317920],
 [283798715,42231539,38083293],
 [184435617,194536201,91024857],
 [125455935,73940941,199396876],
 [146419048,3755119,150174167],
 [129412649,241005688,82471376],
 [182971295,109602556,4626890],
 [144540747,186135590,42729376],
 [82827260,211121411,6001710]
];
const seen=new Set();
for(const [x,y,z] of rows){
 if((x+y)%N!==z)throw Error("sum");
 for(const w of [x,y,z]){
  const k=label(w%P,w%Q);
  if(!id.has(k)||seen.has(k))throw Error("orbit");
  seen.add(k);
 }
}
if(seen.size!==120)throw Error("coverage");
```

The [short-hop upper bound](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) and route realization of each Schur triple then give the formula for either hop cap. Compare [Lagrange's golden-ratio rails](https://github.com/eliottcassidy2000/math/commit/49300b843722b0b0a94ff63690cf4147b8c8aab9): they leave a tiny explicit exchange board after removing regular rails. The transfer is the finite corner, not an assumption that the golden generator acts on the present relative-phase chart.

Archive draws: [March topology phase analysis](https://github.com/eliottcassidy2000/math/commit/b1f0d91b74f027bafcb8709ab6ba24993d94e349) suggested asking which orbit invariant actually distinguishes states; here phase is a CRT congruence, not a homology class. [July golden-corner census](https://github.com/eliottcassidy2000/math/commit/1a7eb34b5d40acc06d005e46d91da8d8b71afe7a) motivates checking the exceptional corner directly rather than invoking a generic metallic classification. [November Moore sheet certificate](https://github.com/eliottcassidy2000/math/commit/311202ddc7ae38107ae1bc0c059157e098b6e99f) motivates verifying disjoint simultaneous assignments rather than passing separate local counts.
