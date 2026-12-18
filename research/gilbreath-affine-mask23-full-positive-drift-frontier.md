# Complete affine-drift Pareto frontier for masks 23 and 232

The [rational-phase lift criterion and frontier through drift one million](https://github.com/eliottcassidy2000/math/blob/572182fe2ac12eb611305b61dd380e9575fba742/research/gilbreath-rational-phase-always-lifts-and-intermediate-frontier.md) extend to the complete positive-drift frontier for this mask pair. There are exactly **six nondominated drift/peak points**:
```
drift                     peak       one ordered pair (U,V), mask 23
30                        523272     (18,523272)
60                        127620     (30,127620)
240                       180        (180,30)
32256000000               126        (84,126)
14414711956470000000      108        (108,102)
2^8·3^93·5^27             18         (18,12)
```
The last pair swaps the heights of the [mask-232 minimum](https://github.com/eliottcassidy2000/math/blob/83e4bcd4197e318407038fefe14c54724bdce2ee/research/gilbreath-minimal-smooth-drift-at-height-18.md). This classifies pairs of numerical budgets, not the uniqueness of attaining ordered tapes.

Completeness. Every admissible tape with peak at least 180 and drift above one million is dominated by (240,180). The linked drift-through-one-million census therefore handles the entire peak≥180 region. In the remaining region there are finitely many positive even pairs with peak 18 through 178, and only drifts at most the known height-18 winner need be considered. The flat-prime conditions imply 30|h, 6|(V−U), 15|(U+V), and that every odd prime dividing h divides U+V. As U and V are even, (U+V) is a multiple of 30. Thus for each numerical pair the possible prime factors of the drift are exactly confined to {2,3,5} plus the odd prime divisors of U+V. Enumerate exponent tuples by exact integer inequalities, not raw integers up to the 66-digit maximum. Test each phase sign against the quadratic wheel at primes not dividing h. The universal five-shift tail above 4096 certifies every survivor. Sweep peaks upward and keep only strictly smaller drifts; equality on drift is dominated by the already seen lower peak.

```js
const H=2n**8n*3n**93n*5n**27n,C=new Uint8Array(4097),ps=[];
for(let p=2;p<=4096;p++)if(!C[p]){
 if(p>=7)ps.push(p);for(let i=p*p;i<=4096;i+=p)C[i]=1;
}
function pow(x,n,p){let y=1;for(;n;n>>=1,x=x*x%p)if(n&1)y=y*x%p;return y;}
const mod=(x,p)=>(x%p+p)%p, banks=[];
for(const p of ps){
 const Q=new Uint8Array(p).fill(1),G=new Uint8Array(p);
 for(let i=0;i<p;i++)Q[i*i%p]=0;
 for(let d=0;d<p;d++){
  const S=[0,-7-8*d,-12-16*d,-15-24*d,-16-16*d].map(x=>mod(x,p));
  for(let z=0;z<p;z++)if(S.every(x=>Q[(x+z)%p])){G[d]=1;break;}
 }
 if(G.includes(0))banks.push([p,G,Uint16Array.from({length:p},(_,x)=>x?pow(x,p-2,p):0)]);
}
function test(h,d){
 for(const [p,g,iv] of banks){
  const r=Number(h%BigInt(p));
  if(r&&!g[mod(d*iv[r],p)])return false;
 }
 return true;
}
let limit=H,F=[];
for(let peak=18;peak<180;peak+=2){
 let found=null;
 for(let low=2;low<peak;low+=2){
  const S=peak+low;if(S%30||(peak-low)%6)continue;
  const P=[2,3,5,...ps.filter(p=>S%p===0)];
  function rec(i,h){
   if(i===P.length){
    for(const d of [peak-low,low-peak])if(test(h,d)){
     found=[h.toString(),peak,low,d];limit=h-1n;break;
    }
    return;
   }
   const p=BigInt(P[i]);if(i<3)h*=p;
   while(h<=limit){rec(i+1,h);h*=p;}
  }
  rec(0,1n);
 }
 if(found)F.push(found);
}
if(JSON.stringify(F)!==JSON.stringify([["449476273228394003866324867145293499338377233505249023437500000000",18,12,-6],["14414711956470000000",108,102,-6],["32256000000",126,84,42]]))throw Error('frontier');
```
The two new middle drifts factor as 2^15·3²·5^6·7 and 2^7·3^6·5^7·7^11, respectively. Both use a block total of 840: one uses a much deeper prime-7 power to keep the peak down. This is an all-prime wheel frontier for two normalized masks, not a theorem that actual consecutive prime runs realize these bounds, or that other masks cannot do better at larger drifts.
