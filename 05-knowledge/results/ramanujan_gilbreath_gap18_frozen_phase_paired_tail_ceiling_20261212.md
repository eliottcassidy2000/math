# Cap 18: the frozen opposite-phase seed stops at 157 sites

Freeze the first 128 half-offsets of **both** of [Erdős's 157-site words](https://github.com/eliottcassidy2000/math/commit/c6ac819382b07df89b5a22b067a0beb5784b97b9), not their last 29. Continue each with its uniquely determined order-93 phase, with positive half-gaps at most nine, and require a common prime wheel on the union.

**The exact ceiling from those fixed prefixes is still 157 sites.** There are exactly 63 possible tails for each word at that ceiling, all ending at 941, and **all 3,969 ordered pairs** of those tails coexist on a common wheel. The two continuations are allowed to differ in value, not just to share a literal tail. Every continuation at the ceiling is binary by difference row 18 and has final apex zero. This is a finite control, not a global length ceiling, a height-six witness, or a prime occurrence.

## Why one tail search is enough

The prefixes end at the same half-offset, and their phase bits agree from index 128 through 157 inclusive (the phase words differ at eight earlier positions). If a pair of tails reaches 158 sites, either individual tail can be copied to the other prefix: the phase and gap conditions are unchanged and the union only shrinks. Thus for an upper bound it suffices to explore literally common tails. For the exact 157-site paired count, the 63 common-tail options give all individual possibilities by the same argument. The replay checks all 63² unions without imposing equal tail values.

Maintain, for each tested prime q, the missing half-offset residues of the union of the two prefixes and the common tail chosen so far. A candidate parity-compatible next offset clears at most one bit at each prime. Prune exactly when a last bit is cleared. At length at most 158 with a common tail, there are at most 166 distinct half-offsets, so testing the odd primes up to 166 is exhaustive. The full cap-nine search has 4,989 nodes and 1,118 leaves; exactly 63 nodes reach 157, none 158.

## Small obstruction and exact gap relaxation

* With the prefix wheel through 47 there are **126** length-158 common tails. Adding 53 rules all of them out; 53 is the first cutoff among initial prime wheels.
* In fact **{3,5,7,11,13,23,29,53}** already certifies the ceiling. Removing any one prime from this particular bank allows at least one length-158 tail that passes the remaining bank. This is inclusion-minimal, not a claim of minimum cardinality among every possible bank.
* Allowing half-gaps of 10 or 11 does not help extend these same two prefixes to 158. Half-gap cap **12** is sharp: take this common tail of 30 half-gaps:
```
7,6,3,2,7,2,1,2,6,7,8,10,9,5,6,1,11,3,6,10,9,9,2,6,10,3,5,7,5,12
```
It preserves the opposite phases and a common wheel at every prime. In ordinary offsets the relaxed cap is 24 rather than 18. The literal frozen-prefix distinction matters: this does not exclude a different pair of length-158 cap-18 words.

## Replay

```js
const [w,e]=["696969669669369398693468795964989427624869732946591987353786993468973299736566789495792375496837539973956433938973296672199695976545636634695693946992643353",[[55,3],[78,3],[87,3],[88,1],[89,3],[110,-1],[120,1],[121,3]]];
const ar=[0];for(const x of w)ar.push(ar.at(-1)+Number(x));const br=ar.slice();for(const [i,d] of e)br[i]+=d;
const prime=q=>{for(let j=2;j*j<=q;j++)if(q%j===0)return false; return q>=2;};
const pp=Array.from({length:400},(_,i)=>i+3).filter(prime);
const union=[...new Set([...ar,...br])];
const base=pp.map(q=>{const seen=new Set(union.map(x=>x%q));return Array.from({length:q},(_,j)=>j).filter(j=>!seen.has(j));});


const MAX=158;
function search(n,w=pp,cap=9,early=false){
 const x=ar.slice(0,n), y=br.slice(0,n), U=ar.slice(0,128);
 const wheel=w.filter(p=>p<=MAX+8);
 const all=[...new Set([...x,...y])];
 let masks=wheel.map(q=>{let z=(1n<<BigInt(q))-1n;for(const a of all)z&=~(1n<<BigInt(a%q));return z;});
 let best=x.slice(), nodes=0, leaves=0, m157=0, m158=0;const end={}, samples=[];
 function go(R){
  nodes++;
  if(x.length>best.length)best=x.slice();
  if(x.length===157){samples.push(x.slice(n));m157++;end[x.at(-1)]=(end[x.at(-1)]??0)+1;}if(x.length===MAX){m158++;return;}
  const last=x.at(-1), need=U[x.length%128]&1;
  const poss=[];
  for(let a=last+1;a<=last+cap;a++)if((a&1)===need){
   const next=[];let ok=true;for(let j=0;j<wheel.length;j++){
    const r=R[j]&~(1n<<BigInt(a%wheel[j]));if(!r){ok=false;break;}next.push(r);
   }
   if(ok)poss.push([a,next]);
  }
  if(!poss.length)leaves++;
  for(const [a,next] of poss){x.push(a);go(next);x.pop();if(early&&m158)return;}
 }
 go(masks);
 return {n,nodes,leaves,m157,m158,end,samples,len:best.length,tail:best.slice(n).map((a,i)=>a-(best[n+i-1]))};
}


function phase(a){
 const u=a.slice(0,93).map(x=>x&1), tap=Array.from({length:93},(_,i)=>i).filter(i=>(i&93)===i);
 for(let j=93;j<158;j++)u.push(tap.reduce((s,x)=>s^u[j-93+x],0));
 if(a.some((x,i)=>(x&1)!==u[i]))throw Error("phase");
 const z=Array(4).fill(0);
 for(let j=0;j<32;j++)z[j%4]^=u[j]^u[j+64];
 if(z.some(v=>v!==z[0]))throw Error("sector");
 return [u,z[0]];
}
const [u,z]=phase(ar),[v,t]=phase(br);
if(z===t||u.slice(128).some((x,i)=>x!==v[128+i]))throw Error("common tail phase");
const horizon=search(128,pp);
if(horizon.nodes!==4989||horizon.m157!==63||horizon.m158||JSON.stringify(horizon.end)!=='{"941":63}')throw Error("census");
const X=[...new Set([...ar.slice(0,128),...br.slice(0,128)])];
let pairs=0;
for(const a of horizon.samples)for(const b of horizon.samples){
 const U=[...new Set([...X,...a,...b])];
 if(pp.filter(q=>q<=U.length).every(q=>new Set(U.map(x=>x%q)).size<q))pairs++;
}
if(pairs!==3969)throw Error("paired tails");
const W=[3,5,7,11,13,23,29,53];
if(search(128,W,9,true).m158||W.some(p=>!search(128,W.filter(q=>q!==p),9,true).m158))throw Error("wheel");
if(search(128,pp.filter(q=>q<=47),9).m158!==126)throw Error("prime 53 cutoff");
const C=[10,11,12].map(b=>search(128,pp,b,true));
if(C[0].m158||C[1].m158||C[2].m158!==1||C[2].tail.join(",")!=="7,6,3,2,7,2,1,2,6,7,8,10,9,5,6,1,11,3,6,10,9,9,2,6,10,3,5,7,5,12")throw Error("cap lift");


function endTable(a){
 let r=a.slice(1).map((x,i)=>x-a[i]),k=0,first=-1;
 for(;;){
  if(first<0&&Math.max(...r)<=1)first=k;
  if(r.length===1)return [first,r[0]];
  r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));k++;
 }
}
for(const p of [ar,br])for(const tail of horizon.samples)
 if(endTable([...p.slice(0,128),...tail]).join()!=="18,0")throw Error("height control");

```
