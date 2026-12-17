# The same ordinary guard modulus splits under one erased prime

The four eligible 13-site templates in the restricted 6/12-gap alphabet have the [same ordinary least guard modulus, 43#](https://github.com/eliottcassidy2000/math/blob/b3c10c3439286112f1ad627224f547d2869ead92/research/gilbreath-thirteen-site-minimum-crt-guard-modulus.md). Retain the trusted odd-start mark and require every skipped even site to stay guarded after **any one odd prime is removed**. The optimum now distinguishes the two reflection pairs:

| Template pair | Minimum odd guard primes | Minimum modulus including parity |
|---|---:|---:|
| Outer (282,1416) | **29** | **113#** |
| Middle (564,708) | **30** | **127#** |

The same winning prime sets attain both objectives. These are exact all-prime CRT covering optima. This is not an assertion of consecutive-prime occurrences, and is a different fault model from one erroneous prime test or removal of the parity mark.

## Reduction before search

Each skipped even site must be hit at least twice by distinct primes. A small-prime phase determines a hit mask that must avoid every marked offset. Record two disjoint masks: `un` for sites hit zero times and `twice` for sites hit at least twice. The remaining number of hits needed is 36+|un|−|twice|. For a prime ≥53 the even offsets (marked or skipped) are pairwise distinct modulo that prime, so it can supply *any one* desired hit and never two. The cheapest large-prime completion at total deficit d uses exactly the d smallest primes ≥53, including two different primes when one site needs two hits. This reduction quantifies over all sufficiently large primes, not just a finite cutoff. In the prime-count version one may discard small-prime masks which have size one: replace the single hit with a fresh large prime at the same count. In the product version no such discard is used.

The finite exact search considers each small prime 3,…,47 once, either skipping it or choosing one admissible phase. For a lower bound only, give every as-yet-unused prime its largest mask size regardless of the current uncovered set. The stored (stage,zero-mask,saturated-mask) chart only drops a state when an equal or lower cost can continue from the same chart. Phases with identical masks have identical effects and costs, so one representative suffices. Reconstruct a certificate by assigning the missing hits one by one to the cheapest new primes; the code checks the actual divisibility and nondivisibility of all chosen residues before accepting. Reflection x↦96−x and r↦−96−r transfers each result to its companion.

## The old optimal phases also separate, but do not give the new optima

The [ordinary whole-phase count](https://github.com/eliottcassidy2000/math/blob/08e7d959fb458deeaa6b12ab339cda214a7a5381/research/gilbreath-43-primorial-exact-guard-phase-census.md) is 2,205 (outer) versus 5,386 (middle) per template. If those old phases must be retained and only primes ≥53 can be added, an outer phase leaves at least 17 singly covered holes (two phases attain it), and a middle phase at least 18 (three phases attain it). In increasing order of singleton count the histograms are
```
outer  17–24: 2,17,84,313,692,722,351,24
middle 18–27: 3,39,199,491,806,1302,1396,906,224,20.
```
This smaller check tracks the same two masks but restricts to primes through 43 and to worlds with all holes hit at least once. Each such phase uses every odd prime essentially by the old thirteen-prime minimality result. The new outer robust optimum can leave sites unguarded in its small-prime stage and spend two late primes there: insisting that a previously optimal full cover survive unchanged can be more expensive. Raw phase abundance and sharp fault-tolerant price therefore distinguish different aspects of the four shapes.

## Exact replay for both new optima (JavaScript BigInt)

```js
const T=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96],[0,6,12,24,30,36,42,54,66,72,84,90,96],[0,6,12,18,30,36,42,48,60,72,78,90,96]];
const primes=[];
for(let p=2;p<=47;p++) if(primes.every(q=>q*q>p || p%q)) primes.push(p);
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
function global2(L,unit){
 const H=Array.from({length:47},(_,i)=>2+2*i).filter(x=>!L.includes(x)),full=(1n<<36n)-1n;
 const P=primes.filter(x=>x>2).map(p=>{const A=new Map;for(let r=0;r<p;r++)if(L.every(x=>(r+x)%p)){let m=0n;H.forEach((x,i)=>{if((r+x)%p===0)m|=1n<<BigInt(i);});if(m&&(!unit||pop(m)>=2))A.set(m,r);}return [p,[...A],Math.max(0,...[...A.keys()].map(pop))];}).filter(a=>a[1].length).sort((a,b)=>b[2]-a[2]||a[1].length-b[1].length);
 const big=[];for(let p=53;big.length<72;p++)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q))big.push(p);
 const n=P.length, add=(a,b)=>unit?a+b:a*b,cost=x=>unit?1n:BigInt(x),zero=unit?0n:1n;
 const C=Array.from({length:n+1},()=>[]);C[n][0]=zero;
 for(let i=1;i<=72;i++)C[n][i]=add(C[n][i-1],cost(big[i-1]));
 for(let i=n-1;i>=0;i--)for(let d=0;d<=72;d++){let a=C[i+1][d],b=add(cost(P[i][0]),C[i+1][Math.max(0,d-P[i][2])]);C[i][d]=a<b?a:b;}
 let best=C[n][72],calls=0, witness;const seen=Array.from({length:n},()=>new Map());
 function go(i,un,twice,c,w){
  calls++;const d=36+pop(un)-pop(twice);if(add(c,C[i][d])>=best)return;
  if(i===n){best=add(c,C[n][d]);const repairs=[];for(let j=0;j<36;j++)if(!(twice>>BigInt(j)&1n)){
 const p=big[repairs.length];repairs.push([p,(p-H[j]%p)%p]);
 if(un>>BigInt(j)&1n){const pp=big[repairs.length];repairs.push([pp,(pp-H[j]%pp)%pp]);}
 }witness=[...w,...repairs];if(repairs.length!==d)throw Error("deficit");
 if(L.some(h=>witness.some(([p,r])=>(h+r)%p===0))||H.some(h=>witness.filter(([p,r])=>(h+r)%p===0).length<2))throw Error("coverage");
 if(witness.reduce((a,[p])=>add(a,cost(p)),cost(2))!==best)throw Error("price");return}
  const key=un|(twice<<36n);if((seen[i].get(key)??best)<=c)return;seen[i].set(key,c);
  const [p,A]=P[i];for(const [mask,r] of A)if(mask&~twice){w.push([p,r]);go(i+1,un&~mask,twice|(mask&~un),add(c,cost(p)),w);w.pop();}go(i+1,un,twice,c,w);
 }
 go(0,full,0n,cost(2),[]);return {best:String(best),calls,witness};
}
const result=T.slice(0,2).map(t=>[global2(t,true),global2(t,false)]);
const expected=[[30,113],[31,127]];
for(let i=0;i<2;i++){
 const [count,prod]=expected[i];
 const primorial=BigInt(Array.from({length:prod-1},(_,k)=>k+2).filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,k)=>k+2).every(q=>p%q)).reduce((v,p)=>v*BigInt(p),1n));
 if(result[i][0].best!==String(count)||result[i][1].best!==String(primorial))throw Error("census");
}console.log(JSON.stringify(result));
```
