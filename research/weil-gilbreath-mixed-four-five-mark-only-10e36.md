# No marked-prime starts through 10³⁶ for the named mixed quadruples or nearest quintuple

For the **26** marked-admissible placements in the [mixed four-block census through start spread 10¹²](https://github.com/eliottcassidy2000/math/blob/9ddc17122e072151a2fbef45c556f7ea06118116/research/gilbreath-mixed-four-block-eight-prime-test-bank.md), no first start through **10³⁶** can put primes at all the marks. The same is true for the [nearest marked-admissible five-block placement](https://github.com/eliottcassidy2000/math/blob/32969128af31ad22c731bd162a863ba77adeddc4/research/erdos-gilbreath-mixed-five-block-wheel-threshold.md) and its reflection. This excludes the named placements as actual consecutive-prime windows throughout that range **without any assumption on which primes divide the holes**.

The five-block case alone needs only marked-prime screens through 103. The four-block list needs through 131, and 131 is sharp for the increasing-prime screen: exactly one oriented placement/start pair survives through 127. It is the placement c,C,B,c at offsets (0,327455893522,667954619964,835705891020), with start
```
428984153765436087396028118951325517
```
Its marks at offsets 327455893600 and 667954620120 have divisor 131. This is not a minimum over arbitrary non-prefix sets of screening primes; it is the least final prime of a consecutive-prime screen.

## Computation and scope

A mark at x forbids start residue −x modulo p whenever the mark is above p. As in the [single-tape all-phase sieve](https://github.com/eliottcassidy2000/math/blob/a5d91606bdbcc977f6c079f57b86d79c1937c99d/research/littlewood-gilbreath-span294-all-phase-exclusion-through-10e24.md), a prime with just one allowed residue imposes an obligatory CRT digit. Join all such digits first. As a size optimization, extend those CRT classes using the tightest remaining allowed fractions until each class has at most 100,001 starts in the range. Each surviving class consists of s+M j; for a remaining prime p every forbidden offset gives a forbidden progression of j since M is invertible modulo p. No possible start can escape this split: all discarded classes already hit a mark, and a CRT representative above the bound has no smaller positive lift.

Small starts through 2000 are tested directly on the first block. All obligatory CRT representatives exceed 2000. The 26 quadruple rows contribute 14,576 classes after the selected CRT extensions and 40,814,623 class/start pairs before the last sieve. The two five-block rows contribute eight classes apiece and 19,857 and 19,859 pairs respectively. These counts may include the same integer as a start for different placements. Exact BigInt keeps starts and CRT moduli unrounded; all offset residues and within-class array indices are safely exact ordinary integers.

This uses the same placements as the [weighted hole-fence census](https://github.com/eliottcassidy2000/math/blob/da484a03c17ab50bac3c8f7fa25b3bb487cb0e31/research/gilbreath-first-five-hole-fence-193-and-quad-phase-census.md), but removes every composite-side constraint, including the 193 guard. The fact that a placement admits a small-prime *hole* fence does not fulfill even its marked-prime test. Conversely, the largest *screening* divisor of a mark here is not comparing like with like to the largest *guard* allowed on the holes. No inference is made for placements outside the stated lists or higher starts, and no uniform gap or iterated-difference theorem follows.

## Exact replay (JavaScript)

A row encodes the tape indices in order A,B,C,a,b,c and the named relative starts. The two metadata columns on the inherited rows describe composite fences and are not used in the calculation.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const rows=[
[[0,0,5,5],[0,219969569820,270150898386,387720840876],131,"192"],
[[0,0,5,2],[0,508428650730,755377890636,941392904578],179,"26551931192480"],
[[0,1,5,2],[0,508428650730,755377890636,941392904578],179,"6540885143744"],
[[1,0,2,1],[0,293813309790,432964253848,873408586050],167,"7067922774528"],
[[2,2,3,3],[0,117569942490,167751271058,387720840878],131,"192"],
[[2,2,3,5],[0,117569942490,167751271058,508249997498],139,"12"],
[[2,2,4,5],[0,117569942490,167751271058,508249997498],139,"12"],
[[2,0,5,5],[0,340498726442,390680055008,508249997498],139,"12"],
[[2,1,5,5],[0,340498726442,390680055008,508249997498],139,"12"],
[[2,4,5,2],[0,167751271058,508249997498,835705891020],149,"763488"],
[[2,3,5,5],[0,50181328568,390680055008,894423755468],149,"192"],
[[2,4,5,5],[0,50181328568,390680055008,894423755468],151,"276"],
[[2,2,0,5],[0,503743700460,844242426902,894423755468],149,"192"],
[[2,2,1,5],[0,503743700460,844242426902,894423755468],151,"276"],
[[2,5,5,0],[0,179411107118,747628647008,901800387362],139,"432"],
[[2,5,5,1],[0,179411107118,747628647008,901800387362],139,"288"],
[[2,4,3,0],[0,77175565838,668594764208,943295661182],149,"217728"],
[[2,4,3,1],[0,77175565838,668594764208,943295661182],151,"29901312"],
[[3,2,2,5],[0,154171740352,722389280242,901800387360],139,"432"],
[[3,0,1,5],[0,274700896974,866120095344,943295661180],149,"217728"],
[[4,5,3,4],[0,440444332200,579595276260,873408586050],167,"7067922774528"],
[[4,2,2,5],[0,154171740352,722389280242,901800387360],139,"288"],
[[4,0,1,5],[0,274700896974,866120095344,943295661180],151,"29901312"],
[[5,2,1,5],[0,327455893522,667954619964,835705891020],149,"763488"],
[[5,2,3,3],[0,186015013942,432964253850,941392904580],179,"26551931192480"],
[[5,2,4,3],[0,186015013942,432964253850,941392904580],179,"6540885143744"],
[[1,5,2,3,2],[0,248064704256,3912766840108,4668144730746,4960857143368],193,"493146823260"]
];
const P=Array.from({length:192},(_,i)=>i+2).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;
 return true;
});

const input=[...rows,[...[rows.at(-1)[0].slice().reverse().map(i=>(i+3)%6),rows.at(-1)[1].map((_,i)=>{const [w,h]=rows.at(-1),j=w.length-1-i;return h.at(-1)+X[w.at(-1)].at(-1)-h[j]-X[w[j]].at(-1)})]]];
const primes=Array.from({length:130},(_,i)=>i+2).filter(p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;});
const B=10n**36n, tally=[];
for(const [w,h] of input) {
 const A=w.flatMap((j,i)=>X[j].map(x=>h[i]+x));
 const pairs=primes.map(p=>{const no=new Set(A.map(x=>(p-x%p)%p));const yes=Array.from({length:p},(_,a)=>a).filter(a=>!no.has(a));return {p,P:BigInt(p),yes,no:[...no]}});
 const prime0=x=>x>=2&&primes.every(p=>p*p>x||x%p!==0);
 for(let s=2;s<=2000;s++)if(X[w[0]].every(z=>prime0(s+z)))throw Error("small");
 let start=0n,M=1n;
 for(const {P,yes} of pairs.filter(x=>x.yes.length===1)){while(start%P!==BigInt(yes[0]))start+=M;M*=P;}
 if(start<=2000n)throw Error("tiny CRT root");
 const available=pairs.filter(x=>x.yes.length>1).sort((a,b)=>a.yes.length*b.p-b.yes.length*a.p||a.p-b.p);
 const basis=[]; let step=M;
 for(let i=0;B/step>100000n;i++){const e=available[i];basis.push(e);step*=e.P;}
 const chosen=new Set(basis.map(x=>x.p));
 const rest=pairs.filter(x=>x.yes.length!==1&&!chosen.has(x.p));
 let total=0n, phases=0, max=0, ws=[], checkpoint=0, nonzero=[];
 function sieve(s){
  const N=1+Number((B-s)/step), used=new Uint8Array(N);let left=N;
  total+=BigInt(N);phases++;
  for(const {p,P,no} of rest){
   const a=Number(s%P),m=Number(step%P);let inv=1;while((m*inv)%p!==1)inv++;
   for(const t of no){const u=(t+p-a)*inv%p;
    for(let j=u;j<N;j+=p)if(!used[j]){
     used[j]=1;if(!--left){
      if(p>=max){if(p>max){max=p;ws=[];}const k=s+BigInt(j)*step;const b=A.filter(z=>(k+BigInt(z))%P===0n);ws.push([k.toString(),b]);}
      return;
     }
    }
   }
   if(p===127)checkpoint+=left;
  }
  for(let j=0;j<N;j++)if(!used[j])nonzero.push(String(s+BigInt(j)*step));
 }
 function dfs(i,s,m){
  if(s>B)return;
  if(i===basis.length){sieve(s);return;}
  const {p,P,yes}=basis[i],a=Number(s%P),b=Number(m%P);let inv=1;while((b*inv)%p!==1)inv++;
  for(const z of yes)dfs(i+1,s+m*BigInt((z+p-a)*inv%p),m*P);
 }
 dfs(0,start,M);
 tally.push({w,h,basis:basis.map(x=>x.p),M:String(M),start:String(start),step:String(step),phases,total:String(total),checkpoint,max,ws,nonzero});
}
const got=tally.map(z=>[z.w,z.basis,z.phases,z.total,z.checkpoint,z.max]);
const want=[[[0,0,5,5],[79,71,67,89,61],216,"754266",0,109],[[0,0,5,2],[73,53,79,47,83,89],480,"1433808",0,113],[[0,1,5,2],[73,53,79,47,83,89],480,"1433808",0,109],[[1,0,2,1],[89,79,73],64,"223482",0,109],[[2,2,3,3],[79,71,67,89,61],216,"754268",0,113],[[2,2,3,5],[73,79,97,89],180,"460077",0,109],[[2,2,4,5],[73,79,97,89],180,"460077",0,109],[[2,0,5,5],[73,79,97,89],180,"460078",0,109],[[2,1,5,5],[73,79,97,89],180,"460078",0,109],[[2,4,5,2],[73,67,61,79,71,103],3600,"10862202",0,127],[[2,3,5,5],[73,61,89,59,83,67],216,"717921",0,109],[[2,4,5,5],[73,61,89,59,83,67],216,"717921",0,109],[[2,2,0,5],[73,61,89,59,83,67],216,"717914",0,109],[[2,2,1,5],[73,61,89,59,83,67],216,"717914",0,109],[[2,5,5,0],[73,71,67,83,79],72,"269600",0,113],[[2,5,5,1],[73,71,67,83,79],72,"269600",0,113],[[2,4,3,0],[109,79,71,61,103],648,"1201847",0,113],[[2,4,3,1],[109,71,61,79,103],864,"1602461",0,107],[[3,2,2,5],[73,71,67,83,79],72,"269595",0,109],[[3,0,1,5],[109,79,71,61,103],648,"1201846",0,113],[[4,5,3,4],[89,79,73],64,"223488",0,113],[[4,2,2,5],[73,71,67,83,79],72,"269595",0,109],[[4,0,1,5],[109,71,61,79,103],864,"1602466",0,107],[[5,2,1,5],[73,67,61,79,71,103],3600,"10862683",1,131],[[5,2,3,3],[73,53,79,47,83,89],480,"1433814",0,109],[[5,2,4,3],[73,53,79,47,83,89],480,"1433814",0,109],[[1,5,2,3,2],[89,83,71],8,"19857",0,103],[[5,0,5,2,4],[89,83,71],8,"19859",0,103]];
if(JSON.stringify(got)!==JSON.stringify(want)||tally.some(z=>z.nonzero.length))throw Error("census");
const last=tally[23];
if(JSON.stringify(last.ws)!=="[[\"428984153765436087396028118951325517\",[327455893600,667954620120]]]")throw Error("last witness");

```
