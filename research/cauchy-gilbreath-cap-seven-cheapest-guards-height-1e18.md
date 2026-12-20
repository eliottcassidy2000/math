# The 96 cheapest cap-seven guard phases fail through 10^18 in both directions

For half-gap word `765154515673` and its reversal, the **96 complete guard phases through 37 have no marked-prime hit at positive starts up to 10^18**. Forward: 12,936,716 starts. Reverse: 12,936,719. In each orientation exactly 14 pass all marked-divisibility tests through 30,000. Each of these 28 has a named marked composite. The largest divisor in this final list is 814,603. This extends [Parmenides's 10^15 forward check](https://github.com/eliottcassidy2000/abstract-structures/blob/2f84f24555ed03acfa5c8fdf9a51e86740922dff/abstract-concepts/gilbreath-cap-seven-guard-37-exact-phase-census.md), and does not exclude unguarded phases. In particular Euler's genuine forward nine-run uses a different phase and remains valid.

The phase list is from the [complete phase census](https://github.com/eliottcassidy2000/math/blob/07f407c9e60c0033b603cfd3ec9ad106c874d966/research/cauchy-gilbreath-cap-seven-guarded-phase-veto-bank.md), independently confirmed by [Erdős](https://github.com/eliottcassidy2000/math/blob/fe832e901e46fc03ecc4e1abc77b1a5cd558006a/research/erdos-gilbreath-cap-seven-adjacency-guard-exact-37.md). Both endpoints are inclusive. For each class r, sieve the lift index k via `k ≡ -(r+x) M⁻¹ mod p` for each marked offset x. Reverse by `r ↦ -110-r mod M`. This mirrors the signed cap-eleven join but uses a direct segmented lift sieve, not an interval join. The certificates only use proper divisors.

```js
const M=7420738134810,X=10n**18n,Q=30000;
const R=[10210625813,27168231863,196979173163,324912228413,363296685533,369991426313,397671139253,493124631023,542303216843,566574677693,596098113593,747200992793,895150698083,931343225993,1014872859773,1065277889723,1112165867993,1119513115493,1156062659393,1159237442543,1266133249253,1313555012243,1369040421773,1380073749563,1436189192693,1730808514823,1744447570253,1864585743893,2127904869863,2192834955953,2198690925203,2207878067783,2537093329643,2599511215073,2640948931493,2711071446263,2992254303293,3306634607993,3329386244693,3445771480793,3499439351663,3524556220463,3541070421143,3550803636833,3624954832523,3640101628343,3780636506363,3790075573793,3795783302183,3830934957323,3872122236533,3879667713563,3921298783043,3974966653913,4045615299113,4114103526713,4121421942893,4257147533663,4398325126583,4428483831413,4517177980703,4654028454353,4709666688443,4779789203213,4813822897733,4883644805063,4972911417983,5008556611313,5227903178753,5346988495103,5380727736893,5556152390813,5571608495003,5843359142393,5984548942013,5996981855483,6087448827143,6154604885453,6261500692163,6264675475313,6270940876973,6308572266713,6319516178363,6389325350663,6425880710933,6464374088723,6489394908713,6525587436623,6566995880063,6824640021113,6854163457013,6942372575393,7100211198533,7218205683713,7225035559523,7300270399313];
const last=[[["19190055984850523",110,101573],["944460669909562853",66,48527],["206319901875237923",38,204361],["118822018252020263",66,39671],["978076928456111993",110,31847],["522266327880718193",14,33409],["504679620759224783",90,70793],["27935157778776503",14,36389],["180379927458125783",68,132367],["615250376344088873",78,31481],["995103694575034553",66,73351],["391879720150783373",26,37567],["339534008772487553",78,287503],["868618765743216743",0,34457]],[["394567669694843147",54,178601],["868618765743216737",6,34457],["909306455921210057",72,32869],["216365302559212517",0,814603],["91800685332485147",44,35983],["559543709701010537",6,46133],["931514041541262197",44,37847],["463442475088483757",72,147283],["506274478519675247",84,32173],["458744459885459087",6,35771],["342290544585238367",62,56401],["752975909213819927",42,49103],["198245975635495127",72,74297],["381716305280537567",54,61871]]];
const Z=[0];for(const g of "765154515673")Z.push(Z.at(-1)+2*Number(g));
const U=Array.from({length:54},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const base=[2,3,5,7,11,13,17,19,23,29,31,37];
if(new Set(R).size!==96||R.some(r=>r<=Q||r>=M||Z.some(x=>base.some(p=>(r+x)%p===0))||U.some(x=>base.every(p=>(r+x)%p!==0))))throw Error("classes");
const flag=new Uint8Array(Q+1),P=[];
for(let p=2;p<=Q;p++)if(!flag[p]){
 if(p>37)P.push(p);
 for(let j=p*p;j<=Q;j+=p)flag[j]=1;
}
const B=P.map(p=>{let u=1;while(u*(M%p)%p!==1)u++;return[p,u];});
for(let side=0;side<2;side++){
 const Zs=Z.map(x=>side?110-x:x);
 const F=new Map(last[side].map(([n,x,p])=>[n,[x,p]]));
 let ct=0,nt=0;
 for(const r0 of R){
  const r=side?(M-(r0+110)%M)%M:r0;
  if(r<=Q)throw Error("proper-divisor range");
  const lim=Number((X-BigInt(r))/BigInt(M)),S=new Uint8Array(lim+1);
  ct+=lim+1;
  for(const[p,u] of B){
   const v=r%p;
   for(const x of Zs){const k=((2*p-v-x%p)%p)*u%p;
    for(let i=k;i<=lim;i+=p)S[i]=1;
   }
  }
  for(let i=0;i<=lim;i++)if(!S[i]){
   const N=BigInt(r)+BigInt(i)*BigInt(M), key=String(N);
   const f=F.get(key);if(!f)throw Error("unlisted survivor");
   const [x,p]=f;
   if(!Zs.includes(x)||!prime(p)||N+BigInt(x)<=BigInt(p)||(N+BigInt(x))%BigInt(p))throw Error("witness");
   F.delete(key);nt++;
  }
 }
 if(F.size||nt!==14||ct!==[12936716,12936719][side])throw Error("count");
 console.log({side,ct,nt});
}
```
