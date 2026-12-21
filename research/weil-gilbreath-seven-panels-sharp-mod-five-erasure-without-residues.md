# A single missing mod-5 wheel test is harmless on the seven coarse panels

[Hardy's full mod-15 wheel](https://github.com/eliottcassidy2000/math/blob/7de67e42977186e23f74d4f041a641b3e840b4f9/research/hardy-gilbreath-seven-panels-zero-residue-reads-mod15-wheel.md) reads no actual residues. [Heraclitus's sparse sidecar](https://github.com/eliottcassidy2000/math/blob/6a14c1eaec92c8f77575264f2e8b7ad86fddbbf0/research/heraclitus-gilbreath-seven-panels-optimal-mod-five-compositeness-sidecar.md) tolerates an erased mod-5 check with trusted mod-3 cone starts. We instead keep **no exact residue data**, trust the universal mod-3 wheel throughout, and permit the mod-5 wheel to fail at one later, unknown position (the starting phase is any unit modulo 15). All seven panels still have their correct folded apex, and **two failures do not suffice** for this guarantee. This is a finite certificate about these half-gap bands, not a theorem about arbitrary consecutive primes, and erasing a mod-3 check is a different question.

Starting with any unit mod 15, take either half-gap in the band with the announced parity and advance the state by twice the half-gap. Reject every zero mod 3 and charge one fault for each zero mod 5. Thus accepting tapes of cost at most one simultaneously covers every choice of a missing mod-5 wheel test. No exact endpoint spans enter. Dynamic wheel transitions retain the raw tape for the integer absolute-difference fold; the parity of each apex is already fixed by the input parity vector, so no apex above 1 means it is exactly the actual value.

| Panel endpoint label | Zero failures | Exactly one failure | Apex |
|---|---:|---:|---:|
|8933|99|218|0|
|8951|72|194|1|
|1446829|576|8808|0|
|1446889|192|2632|1|
|1446901|192|3016|1|
|1552079|1728|15336|0|
|1552121|1728|12840|0|

There are 4,587 zero-failure and 43,044 one-failure (phase,tape) pairs. In panel 1552079 the following half-gaps start at the **actual** first coordinate 1551229, meet every mod-3 test, give apex 2, and have exactly two mod-5 hits (38th and 45th arrivals at 1551895 and 1551955):
    
    6 14 10 27 14 6 33 7 2 6 9 1 26 13 8 4 6 3 2 10 8 1 6 5 7 3 12 3 12 3 5 9 3 30 1 6 8 4 3 5 6 3 1 5 7 6 3 3 15 5 15 21

## Archive connections
The [Zeckendorf–Ferrers preimage counts](https://github.com/eliottcassidy2000/math/blob/98fe39706aa44fe585cdf4221a7334fabf125f61/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) separate fixed and free landing states; here we explicitly sum over all eight input phases. The [square-stretched Mondrian sieve](https://github.com/eliottcassidy2000/math/blob/98fe39706aa44fe585cdf4221a7334fabf125f61/research/mondrian-square-axis-scales-sharp-768-pell-gap.md) motivated pricing failed restrictions instead of merely reporting survivor counts. The [frieze–tournament return fibre](https://github.com/eliottcassidy2000/math/blob/98fe39706aa44fe585cdf4221a7334fabf125f61/research/littlewood-mc3-frieze-tournament-tetrahedron-return-fiber.md) separates an interior alteration from its margins; this certification checks interior arrivals rather than imposing the original span.

## Exact replay (JavaScript)
```js
function replay(){
const spec=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const P=[],sieve=new Uint8Array(1552122);
for(let i=2;i<sieve.length;i++)if(!sieve[i]){if(i>2)P.push(i);if(i*i<sieve.length)for(let j=i*i;j<sieve.length;j+=i)sieve[j]=1;}
const out=[];for(const [d,p] of spec){const e=P.indexOf(p),S=P.slice(e-d-22,e+1),b=S.slice(1).map((p,i)=>{const g=(p-S[i])/2,y=1+4*Math.floor((g-1)/4);return y+((g&1)!==(y&1));});const w=[],a=[];
function solve(start,K,stop=false){const ct=Array.from({length:K+1},()=>[0,0]);let witness=null;function go(i,r,k){if(i===b.length){for(let j=0;j<i;j++)a[j]=w[j];for(let j=i-1;j;j--)for(let h=0;h<j;h++)a[h]=Math.abs(a[h]-a[h+1]);ct[k][0]++;if(a[0]>1){ct[k][1]++;witness??=[a[0],w.slice()];return stop;}return false;}
 for(const g of [b[i],b[i]+2]){const y=(r+2*g)%15;if(y%3===0)continue;const l=k+ +(y%5===0);if(l>K)continue;w[i]=g;if(go(i+1,y,l))return true;}return false;
 }go(0,start,0);return {ct,witness};}
out.push({p,cases:[1,2,4,7,8,11,13,14].map(r=>[r,solve(r,1)])});}
return out;
}
const V=replay();
const counts=[0,0];
for(const {cases} of V)for(const [,x] of cases)for(let k=0;k<2;k++){
  counts[k]+=x.ct[k][0];if(x.ct[k][1])throw Error("hot tape");
}
if(String(counts)!=="4587,43044")throw Error("wrong population");
const w=[6,14,10,27,14,6,33,7,2,6,9,1,26,13,8,4,6,3,2,10,8,1,6,5,7,3,12,3,12,3,5,9,3,30,1,6,8,4,3,5,6,3,1,5,7,6,3,3,15,5,15,21];
const P=[];for(let n=1551229;n<=1552079;n++){
  let p=true;for(let d=2;d*d<=n;d++)if(n%d===0){p=false;break;}
  if(p)P.push(n);
}
if(P.length!==w.length+1)throw Error("wrong fixture");
let x=P[0],hits=[];
w.forEach((g,i)=>{
  const actual=(P[i+1]-P[i])/2;
  if((g-actual)%2||Math.floor((g-1)/4)!==Math.floor((actual-1)/4))throw Error("wrong band");
  x+=2*g;
  if(x%3===0)throw Error("bad mod 3");if(x%5===0)hits.push(x);
});
let a=w.slice();while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
if(a[0]!==2||String(hits)!=="1551895,1551955")throw Error("wrong witness");
```
