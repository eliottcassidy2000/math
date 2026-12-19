# Eleven individual wheel predicates are necessary and sufficient

For the [measured 8,192-gap Gilbreath panel](https://github.com/eliottcassidy2000/math/blob/ccb6ec87c75abe24ab5d71703f91728d77736ac6/research/heraclitus-gilbreath-wall-free-six-wheel-cuts-sharp.md), Heraclitus found six cuts at which to apply the complete wheel {3,5,7}. If instead each single cut/prime test is priced separately, the exact minimum is **11**, rather than 18. There are **19** optimal banks, all containing cut 5 modulo 3 and cut 8 modulo both 5 and 7. For example:

| Cut | Test reconstructed mark against these primes |
|---:|:---|
| 1 | 3 |
| 2 | 3, 5 |
| 3 | 3 |
| 4 | 3, 7 |
| 5 | 3, 7 |
| 8 | 3, 5, 7 |

The menu consists of the 27 possible predicates on cuts 1–9, with the usual exception at a mark equal to the testing prime. As in the linked result, the start is 3, the common half-gap cap is 36, and measured mod-8 source and off-wall colors through row 64 are supplied. There are no exact source gap reads, prime-anchor reads, or wall-color reads. The separate full binary reset uses no wheel tests and carries over unchanged.

## Exact search and extension to the full color panel

Instead of deciding whether an individual test passes while branching, record the bit set of every predicate that rejects the reconstructed marks. At fixed right diagonal, reconstructed phase and bad-wall-history bit, keep only inclusion-minimal rejection sets. Future tests and colors depend only on the retained state, and later rejected predicates are unioned, so a larger set cannot produce a new inclusion-minimal obstruction. The phase is kept exactly through mark 7 and modulo 105 (tagged as greater than 7) afterwards. It is forgotten after cut 9. A bad flag is activated only through prefix 65. The 65-prefix pass gives 79 minimal rejection sets; the peak is 14,945 state keys and 52,801 retained masks.

To show sharpness with *all* the colors given, append one more source value and keep only bad histories whose exact truncated diagonals rejoin the measured tape at prefix 66. Its antichain is the **same 79 sets**. Every such history can be continued with the actual source suffix; the diagonals and all later colors then agree, and there are no later wheel predicates. Thus a valid predicate bank must hit every set in the antichain, and hitting them is also sufficient. Pick any unhit clause and branch on its elements to enumerate all minimum hitting sets. This establishes the 11 and 19 counts for the fixed menu; it neither supplies the off-wall colors nor proves Gilbreath.

## Standalone replay

```js
console.log((() => {
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=[3,5,7], actual=primePanel();

const step=(old,u)=>{const d=[u];for(let j=0;j<Math.min(old.length,64);j++)d.push(Math.abs(d[j]-old[j]));return d;};
function add(bank,m){for(const b of bank)if((b&m)===b)return;for(let j=bank.length-1;j>=0;j--)if((bank[j]&m)===m)bank.splice(j,1);bank.push(m);}
function enumerate(splice){
let L=new Map([["|3|0",{d:[],p:3,bad:false,M:[0]}]]), actualD=[], peak=0, peakMasks=0, by=[];
for(let n=1;n<=(splice?66:65);n++){
 actualD=step(actualD,actual[n-1]);let next=new Map;
 for(const {d,p,bad,M} of L.values())for(let u=actualD[0]%8||8;u<=36;u+=8){
  const a=step(d,u);if(a.some((x,j)=>j&&j!==n-1&&((x-actualD[j])%8)))continue;
  let z=p+2*u,m=0,b=bad||(n<=65&&a.at(-1)>1);
  if(n<=9)for(let h=0;h<3;h++)if(z!==P[h]&&z%P[h]===0)m|=1<<(3*(n-1)+h);
  if(n>=9)z=0;else if(z>7)z=105+z%105;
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
if(clauses.length!==79||clauses.slice().sort().join()!==splice.slice().sort().join())throw Error('splice mismatch');
if(clauses.includes(0))throw Error("all tests insufficient");
let solutions=[],best=28;
function walk(mask){
 const rem=clauses.filter(c=>!(c&mask));const w=mask.toString(2).replace(/0/g,"").length;
 if(!rem.length){if(w<best){best=w;solutions=[];}if(w===best&&!solutions.includes(mask))solutions.push(mask);return;}
 if(w>=best)return;
 rem.sort((a,b)=>a.toString(2).replace(/0/g,"").length-b.toString(2).replace(/0/g,"").length);
 for(let r=rem[0];r;r&=r-1)walk(mask|(r&-r));
}
walk(0);
const decode=x=>Array.from({length:27},(_,i)=>[1+(i/3|0),P[i%3],x&(1<<i)]).filter(v=>v[2]).map(v=>v.slice(0,2));
return {peak,peakMasks,by,clauses,clauseCount:clauses.length,best,solutions:solutions.map(decode)};
})());
```


## Wider menu: later cuts help, larger primes alone do not

Keep the same cap and measured colors.

| Last allowed cut | Testing primes | Minimal splice masks | Exact minimum predicates | Optimal banks |
| ---: | :--- | ---: | ---: | ---: |
| 9 | 3, 5, 7, 11, 13, 17, 19 | 127 | 11 | 71 |
| 12 | 3, 5, 7 | 203 | 9 | 9 |
| 12 | 3, 5, 7, 11, 13 | 252 | 9 | 47 |

For example, the three-prime nine-test bank is mod 3 at cuts 2, 4, 5, 7, 10, 12; mod 7 at cuts 3, 8; and mod 5 at cut 8. Each bank in this three-prime optimum uses cuts 10 and 12 mod 3. Adding the two larger primes makes cut 12 modulo 3 optional at the same count. Each line has separately verified early upper bounds and splice lower bounds. This compares adding *locations* with adding *labels*, not the unrestricted prime-wheel problem.

```js
function wider(maxCut,primes,splice) {
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=primes, actual=primePanel();

const step=(old,u)=>{const d=[u];for(let j=0;j<Math.min(old.length,64);j++)d.push(Math.abs(d[j]-old[j]));return d;};
function add(bank,m){for(const b of bank)if((b&m)===b)return;for(let j=bank.length-1;j>=0;j--)if((bank[j]&m)===m)bank.splice(j,1);bank.push(m);}
let L=new Map([["|3|0",{d:[],p:3,bad:false,M:[0n]}]]), actualD=[], peak=0, peakMasks=0, by=[];
for(let n=1;n<=(splice?66:65);n++){
 actualD=step(actualD,actual[n-1]);let next=new Map;
 for(const {d,p,bad,M} of L.values())for(let u=actualD[0]%8||8;u<=36;u+=8){
  const a=step(d,u);if(a.some((x,j)=>j&&j!==n-1&&((x-actualD[j])%8)))continue;
  let z=p+2*u,m=0n,b=bad||(n<=65&&a.at(-1)>1);
  if(n<=maxCut)for(let h=0;h<P.length;h++)if(z!==P[h]&&z%P[h]===0)m|=1n<<BigInt(P.length*(n-1)+h);
  if(n>=maxCut)z=0;
  const key=String.fromCharCode(...a)+"|"+z+"|"+Number(b);
  let v=next.get(key);if(!v){v={d:a,p:z,bad:b,M:[]};next.set(key,v);}
  for(const q of M)add(v.M,q|m);
 }
 L=next;const k=Array.from(L.values(),v=>v.M.length).reduce((a,b)=>a+b,0);peak=Math.max(peak,L.size);peakMasks=Math.max(peakMasks,k);if(n%10===0)by.push([n,L.size,k]);
}
const clauses=[];for(const v of L.values())if(v.bad&&(!splice||v.d.every((x,j)=>x===actualD[j])))for(const m of v.M)add(clauses,m);
if(clauses.includes(0n))throw Error("all tests insufficient");
let solutions=[],best=11;const seen=new Set;
function walk(mask){if(seen.has(mask))return;seen.add(mask);
 const rem=clauses.filter(c=>!(c&mask));const w=mask.toString(2).replace(/0/g,"").length;
 if(!rem.length){if(w<best){best=w;solutions=[];}if(w===best&&!solutions.includes(mask))solutions.push(mask);return;}
 if(w>=best)return;
 rem.sort((a,b)=>a.toString(2).replace(/0/g,"").length-b.toString(2).replace(/0/g,"").length);
 for(let r=rem[0];r;r&=r-1n)walk(mask|(r&-r));
}
walk(0n);
const decode=x=>Array.from({length:maxCut*P.length},(_,i)=>[1+(i/P.length|0),P[i%P.length],x&(1n<<BigInt(i))]).filter(v=>v[2]).map(v=>v.slice(0,2));
return {peak,peakMasks,by,clauses:clauses.map(String),clauseCount:clauses.length,best,solutions:solutions.map(decode)};
}
for(const [last,ps] of [[9,[3,5,7,11,13,17,19]],[12,[3,5,7]],[12,[3,5,7,11,13]]]){
 const a=wider(last,ps,false), b=wider(last,ps,true);
 if(a.best!==b.best || a.solutions.length!==b.solutions.length)throw Error("bounds differ");
 console.log({last,ps,minimum:a.best,banks:a.solutions.length,spliceMasks:b.clauseCount});
}
```


## Joint cost: distinct sites versus individual predicates

With cuts through 12 and primes through 13, the exact joint Pareto points (site budget, individual tests) are **(4,12), (5,10), (6,9)**. Three sites remain impossible. At four sites the optimal bank is unique: cut 4 tests {3,5}, cut 5 tests {3,7,11}, cut 7 tests {5,7}, and cut 8 tests {3,5,7,11,13}. Thus only one of the two [four-site full-wheel schedules](https://github.com/eliottcassidy2000/math/blob/1d82f3dd87c776f7ab55e5f520612a40f30c6ed4/research/gilbreath-wall-free-four-cuts-with-larger-wheel.md) reaches 12 individual predicates. Exactly 17 banks attain 10 with at most five sites, and four attain 9 with at most six. With only {3,5,7}, the corresponding minima at five, six, and seven sites are 11, 10, and 9.

The two antichains (early bad histories and exact splices) coincide for the five-prime 12-cut menu, so the same mask branch gives both bounds. When branching on an unhit clause discard any predicate that would open a site beyond the site budget. The following function uses the clauses returned by wider():

```js
function joint(clauses,k,g) {
 const C=clauses.map(BigInt), seen=new Set;
 let best=30, count=0;
 const weight=x=>x.toString(2).replace(/0/g,"").length;
 function dfs(m,sites){
   if(seen.has(m))return; seen.add(m);
   const cost=weight(m);if(cost>best)return;
   let branch=null;
   for(const d of C)if(!(d&m)){
     const row=[];
     for(let e=d;e;e&=e-1n){
       const b=e&-e, i=b.toString(2).length-1, s=sites|(1<<(i/g|0));
       if(weight(s)<=k)row.push([b,s]);
     }
     if(!row.length)return;
     if(branch===null||row.length<branch.length)branch=row;
   }
   if(branch===null){if(cost<best){best=cost;count=0;}count++;return;}
   if(cost===best)return;
   for(const [b,s] of branch) dfs(m|b,s);
 }
 dfs(0n,0);return {tests:count?best:null,count};
}
const J=wider(12,[3,5,7,11,13],true);
console.log([3,4,5,6].map(k=>[k,joint(J.clauses,k,5)]));
```
