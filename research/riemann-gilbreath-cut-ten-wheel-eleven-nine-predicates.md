# Nine individual wheel predicates, with cut ten and prime eleven

On the 8,192 measured positive half-gaps starting at 3, keep cap 36 and the measured source and off-wall residues modulo 8 through row 64. No positive-depth wall color, exact gap, or extra prime anchor is supplied. Testing a reconstructed mark against one prime at one cut costs one predicate; a mark equal to that prime passes.

[Hardy](https://github.com/eliottcassidy2000/math/blob/7e74e97a7547437975862a6d93c92361172781b6/research/hardy-gilbreath-eleven-individual-wheel-predicates-sharp.md) priced individual predicates at cuts 1–9; [Littlewood](https://github.com/eliottcassidy2000/math/blob/607cabe92371164a086bff13d27da72b67e7a112/research/littlewood-gilbreath-eleven-individual-wheel-tests.md) extended to cut 10. The two extensions, late cut and larger prime, interact:

| Allowed cuts | Allowed primes | Minimum predicates | Optimal banks | Minimal obstruction masks |
|---|---|---:|---:|---:|
| 1–9 | 3,5,7 | 11 | 19 | 79 |
| 1–9 | 3,5,7,11 | 11 | 40 | 100 |
| 1–10 | 3,5,7 | 10 | 12 | 93 |
| 1–10 | 3,5,7,13 | 10 | 19 | 123 |
| 1–10 | 3,5,7,11 | **9** | **1** | 124 |
| 1–10 | 3,5,7,11,13,17,19 | **9** | **1** | 155 |

The unique nine-predicate bank tests **3 at cuts 3, 4, 5, 7, 8 and 10**, and **5, 7 and 11 at cut 8**. In particular, enlarging the menu through prime 19 produces no ties.

The replay adapts Hardy's subset-minimal rejection-set scan to masks wider than 32 bits. With right diagonal, wheel phase, and historical wall failure fixed, a rejection mask containing another can be discarded because all future updates union the same subsequent bits. The phase representative above the largest prime is the wheel modulus plus the residue, preserving both divisibility and the rule that a prime is allowed to equal the mark. The scan through prefix 65 enumerates all minimal early obstructions. Independently, the prefix 66 scan restricted to exact true-diagonal rejoins gives exactly the same masks. The unchanged suffix supplies every later measured color for the latter witnesses. This proves the finite lower bound as well as sufficiency for the early wall. The [wheel-free binary reset](https://github.com/eliottcassidy2000/math/blob/ccb6ec87c75abe24ab5d71703f91728d77736ac6/research/heraclitus-gilbreath-wall-free-six-wheel-cuts-sharp.md) then covers the rest of this panel. No infinite-prime conclusion follows.

## Replay

```js
function replay(PS,K) {
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=PS, actual=primePanel(), W=P.reduce((a,b)=>a*b,1);

const step=(old,u)=>{const d=[u];for(let j=0;j<Math.min(old.length,64);j++)d.push(Math.abs(d[j]-old[j]));return d;};
function add(bank,m){for(const b of bank)if((b&m)===b)return;for(let j=bank.length-1;j>=0;j--)if((bank[j]&m)===m)bank.splice(j,1);bank.push(m);}
function enumerate(splice){
let L=new Map([["|3|0",{d:[],p:3,bad:false,M:[0n]}]]), actualD=[], peak=0, peakMasks=0, by=[];
for(let n=1;n<=(splice?66:65);n++){
 actualD=step(actualD,actual[n-1]);let next=new Map;
 for(const {d,p,bad,M} of L.values())for(let u=actualD[0]%8||8;u<=36;u+=8){
  const a=step(d,u);if(a.some((x,j)=>j&&j!==n-1&&((x-actualD[j])%8)))continue;
  let z=p+2*u,m=0n,b=bad||(n<=65&&a.at(-1)>1);
  if(n<=K)for(let h=0;h<P.length;h++)if(z!==P[h]&&z%P[h]===0)m|=1n<<BigInt(P.length*(n-1)+h);
  if(n>=K)z=0;else if(z>Math.max(...P))z=W+z%W;
  const key=String.fromCharCode(...a)+"|"+z+"|"+Number(b);
  let v=next.get(key);if(!v){v={d:a,p:z,bad:b,M:[]};next.set(key,v);}
  for(const q of M)add(v.M,q|m);
 }
 L=next;const k=Array.from(L.values(),v=>v.M.length).reduce((a,b)=>a+b,0);peak=Math.max(peak,L.size);peakMasks=Math.max(peakMasks,k);if(n%10===0)by.push([n,L.size,k]);
}
const clauses=[];for(const v of L.values())if(v.bad&&(!splice||v.d.every((x,j)=>x===actualD[j])))for(const m of v.M)add(clauses,m);

return {clauses,peak,peakMasks,by};
}
const {clauses,peak,peakMasks,by}=enumerate(false);
const splice=enumerate(true).clauses;
if(clauses.slice().sort().join()!==splice.slice().sort().join())throw Error('splice mismatch');
if(clauses.includes(0n))throw Error("all tests insufficient");
let solutions=[],best=P.length*K+1,seen=new Set();
function walk(mask){if(seen.has(mask))return;seen.add(mask);
 const rem=clauses.filter(c=>!(c&mask));const w=mask.toString(2).replace(/0/g,"").length;
 if(!rem.length){if(w<best){best=w;solutions=[];}if(w===best&&!solutions.includes(mask))solutions.push(mask);return;}
 if(w>=best)return;
 rem.sort((a,b)=>a.toString(2).replace(/0/g,"").length-b.toString(2).replace(/0/g,"").length);
 for(let r=rem[0];r;r&=r-1n)walk(mask|(r&-r));
}
walk(0n);
const decode=x=>Array.from({length:P.length*K},(_,i)=>[1+(i/P.length|0),P[i%P.length],x&(1n<<BigInt(i))]).filter(v=>v[2]).map(v=>v.slice(0,2));
return {peak,peakMasks,by,clauseCount:clauses.length,best,solutions:solutions.map(decode)};
}
for(const [K,P] of [[9,[3,5,7]],[9,[3,5,7,11]],[10,[3,5,7]],[10,[3,5,7,13]],[10,[3,5,7,11]],[10,[3,5,7,11,13,17,19]]]){
 const r=replay(P,K);
 console.log(K,P,r.best,r.solutions.length,r.clauseCount,r.solutions[0]);
}
```
