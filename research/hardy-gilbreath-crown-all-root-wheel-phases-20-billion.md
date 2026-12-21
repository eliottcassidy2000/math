# All ten wheel phases of the nine crown templates, through twenty billion

[Littlewood's named-phase census](https://github.com/eliottcassidy2000/math/blob/7fdb0c8b674a44ea96faf7ffe7832929860d5958/research/littlewood-gilbreath-cap-six-actual-opposite-labels-shared-suffix.md) follows roots 271 mod 2310. If the root phase is unmarked, the same nine half-gap words can occupy exactly ten odd residue classes mod 2310, with different assignments of corners. I scanned all of them through root 20,000,000,000. The named-phase occurrence at 2,420,506,051 is still the only exact consecutive-prime match below that height. The three new pointwise-prime matches in the other phases all fail adjacency; one corner gains three primes even though every one of its prescribed points is prime.

| Root | Phase mod 2310 | Corner | Extra offsets | Consecutive? |
|---:|---:|---:|---|---|
| 7,685,641 | 271 | 2 | 12 | no |
| 1,438,496,341 | 1591 | 6 | 58,72 | no |
| 1,588,821,901 | 1591 | 3 | 30,58,72 | no |
| 2,420,506,051 | 271 | 8 | none | yes |
| 5,244,999,541 | 1321 | 6 | 42,70 | no |

This does not supersede the two higher actual matches at 224,845,326,361 (rejected center) and 342,251,757,811 (opposite accepted label) in the original single-phase scan. It answers a different finite question: whether removing the root mark lowers the first occurrence or separates adjacency failures at a much smaller scale.

**Completeness.** Above 11, a root is odd and every retained point avoids 3,5,7,11. Test the ten supported odd residues, not just the intersection phase. In each residue pre-sieve only positions required by every surviving template. In the final check any odd positions cleared already by the wheel are certainly composite since all searched roots in these phases exceed 11. A base-two Fermat failure is used only as a composite filter, and no passing test certifies primality. Trial division through the square root decides each candidate position and independently every integer in all five displayed intervals. Roots 2,3,5,7,11 are separately checked by literal trial division against all templates.

This is a finite all-phase negative result plus three new adjacency counterexamples to pointwise testing. It is not a nonoccurrence theorem at larger roots, a simultaneous lift, or a proof of Gilbreath.

## Exact replay

```js

const P=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]],Q=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const keys=P.flatMap(a=>Q.map(b=>[...new Set([...a,...b])]));
const M=2310;
function scan(max,selected=null){
 const mark=new Uint8Array(Math.floor(Math.sqrt(max+78))+1),pr=[];
 for(let p=2;p<mark.length;p++)if(!mark[p]){pr.push(p);if(p*p<mark.length)for(let i=p*p;i<mark.length;i+=p)mark[i]=1;}
 const sieve=pr.filter(p=>p<=1291&&M%p!==0).map(p=>{let z=1;while(z*M%p!==1)z++;return [p,z];});
 function ferm(X){let n=BigInt(X),e=n-1n,b=2n,t=1n;while(e){if(e&1n)t=t*b%n;e>>=1n;if(e)b=b*b%n;}return t===1n;}
 function trial(x){if(x<2)return false;for(let p of pr){if(p*p>x)break;if(x%p===0)return false;}return true;}
 let matched=[],tested=[];
 for(let r=1;r<M;r+=2){
  if(selected&&!selected.includes(r))continue;
  const legal=Array.from({length:40},(_,i)=>i*2).filter(s=>[3,5,7,11].every(p=>(r+s)%p!==0));
  const sets=keys.map((L,i)=>[L,i]).filter(([L])=>L.every(s=>legal.includes(s)));if(!sets.length)continue;
  const common=legal.filter(s=>sets.every(([L])=>L.includes(s)));
  const steps=sieve.map(([p,z])=>[p,common.map(s=>{let u=(p-(r+s)%p)*z%p;if(r+M*u+s===p)u+=p;return u;})]);
  const N=Math.max(0,Math.floor((max-r)/M)+1);let alive=0;
  for(let lo=0;lo<N;lo+=2e6){
   const A=new Uint8Array(Math.min(2e6,N-lo));
   for(const [p,L] of steps)for(let u of L){let j=((u-lo)%p+p)%p;if(lo+j<u)j+=p;for(;j<A.length;j+=p)A[j]=1;}
   for(let j=0;j<A.length;j++)if(!A[j]){let x=r+M*(lo+j);if(!common.every(s=>ferm(x+s)))continue;alive++;
    let B=new Set(common);for(const s of legal)if(!B.has(s)&&ferm(x+s))B.add(s);
    if(!sets.some(([L])=>L.every(s=>B.has(s))))continue;
    const T=legal.filter(s=>trial(x+s));const hits=sets.filter(([L])=>L.every(s=>T.includes(s))).map(x=>x[1]);if(hits.length)matched.push([r,x,T,hits,T.length===11]);}
  }
  tested.push([r,N,alive,sets.map(x=>x[1])]);
 }
 return {max,matched,tested};
}

function trialDirect(x){
 if(x<2)return false;if(x%2===0)return x===2;
 for(let p=3;p*p<=x;p+=2)if(x%p===0)return false;return true;
}
function offsets(x){return Array.from({length:79},(_,i)=>i).filter(i=>trialDirect(x+i));}
for(const x of [2,3,5,7,11])if(keys.some(L=>L.every(s=>offsets(x).includes(s))))throw Error("small root");
const H=scan(20000000000);
if(JSON.stringify(H.matched)!=="[[271,7685641,[0,6,10,12,22,28,40,46,52,60,66,78],[2],false],[271,2420506051,[0,6,18,22,28,40,46,52,60,66,78],[8],true],[1321,5244999541,[0,6,18,22,28,36,42,46,52,60,66,70,78],[6],false],[1591,1438496341,[0,6,18,22,28,36,46,52,58,60,66,72,78],[6],false],[1591,1588821901,[0,6,10,18,28,30,36,46,52,58,60,66,72,78],[3],false]]")throw Error("census");
for(const [r,x,T] of H.matched)if(offsets(x).join()!==T.join())throw Error("literal interval");

```
