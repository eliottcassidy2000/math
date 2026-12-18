# A unique three-prime obstruction at seven cap-291 hub returns

[Erdős identified the obstructing triple and showed all pairs pass](https://github.com/eliottcassidy2000/math/blob/6bf2c2b5ad56f43a309b6c68ba287f2819db7cea/research/gilbreath-hub-depth-four-seven-joint-prime-banks.md). Among all `C(158,3)=644956` triples of individually permissive primes up to the automatic cutoff 1261, **only {199,241,263} obstructs**. Above the cutoff a prime cannot veto a fixed physical tuple, so this uniqueness is global within the seven-return bank.

The exact phase and block certificate is especially small. The allowed starts modulo 199 and 263 are 25 and 32, respectively. Modulo 241 they are 16 and 198. With labels 0,1,2 within a ternary block, use bit masks 1,2,4 respectively. The only empty intersection on each branch is:

| Start mod 241 | Return | Block within return | Masks for 199, 241, 263 |
|---:|---:|---:|---|
| 16 | 4 | 5 | 7,4,3 |
| 198 | 1 | 2 | 4,1,7 |

Thus the minimal bank has three primes, but each fixed phase branch conflicts over only **two** of them. Dropping the phase correspondence at 241 would incorrectly allow mixing the two branches. The unique smallest position set is exactly these two named blocks (or their first and fourth complete returns if reading full words). This follows because every prime-phase box also factors into independent internal choices, so selecting either single block leaves the other phase branch viable. Compare the [six-return read certificate](https://github.com/eliottcassidy2000/math/blob/438af0617338fd58d1c93da163ea340a02c38bb2/research/gilbreath-hub-box-depth456-and-two-slot-obstruction.md), where the prime pair is the same across both branches. The depth-selected bank changes; no claim about prime runs or every larger return depth.

## Exact replay

Use O from the five-block compiler linked above. This checks all triples by forming each pair intersection once. The prime order is by increasing number of maximal phase boxes; the sparsest first makes the search small. The conflict certificate returned for the unique triple records the number of maximal boxes at its three primes, the conflicting return masks, and the minimum projection mask (bit zero is the first return).
```js
function census7(O) {

const P=[];function primes(n){const p=[];for(let x=2;x<=n;x++)if(p.every(q=>x%q))p.push(x);return p.filter(p=>p>=17);}
const pc=n=>n.toString(2).split('1').length-1;
const boxsize=B=>B.reduce((z,m)=>z*BigInt(pc(m)),1n);
const contained=(A,B)=>A.every((a,i)=>(a&B[i])===a);
function reduce(B){
 let out=[];
 for(const a of B){if(out.some(b=>contained(a,b)))continue;out=out.filter(b=>!contained(b,a));out.push(a);}
 return out;
}
function intersect(A,B){
 const out=[];
 for(const a of A)for(const b of B){const h=[];for(let i=0;i<a.length;i++){const c=a[i]&b[i];if(!c)break;h.push(c);}if(h.length===a.length)out.push(h);}
 return reduce(out);
}
function unionCount(boxes,m,depth=0){
 if(!boxes.length)return 0n;
 if(boxes.length===1||depth===m)return boxsize(boxes[0].slice(depth));
 const sig=new Map();
 for(let i=0;i<108;i++){const k=1n<<BigInt(i);const ids=[];boxes.forEach((b,j)=>{if(b[depth]&k)ids.push(j)});if(!ids.length)continue;const code=ids.join();if(!sig.has(code))sig.set(code,[ids,0]);sig.get(code)[1]++;}
 let n=0n;for(const [ids,c] of sig.values())n+=BigInt(c)*unionCount(ids.map(i=>boxes[i]),m,depth+1);return n;
}
function run(O,m){
 const all=[];
 for(const p of primes(180*m+1)){
  const R=Array(p).fill(0n);
  O.forEach((w,i)=>{const bad=new Set(w.map(o=>(p-o%p)%p)); for(let r=0;r<p;r++)if(!bad.has(r))R[r]|=1n<<BigInt(i);});
  const H=reduce(R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(h=>h.every(Boolean)));
  if(H.length)all.push({p,H,w:H.reduce((s,B)=>s+boxsize(B),0n)});
 }
 all.sort((a,b)=>a.w<b.w?-1:a.w>b.w?1:a.p-b.p);
 let B=all[0].H, count=unionCount(B,m),steps=[[all[0].p,B.length,count.toString()]];
 for(const {p,H} of all.slice(1)){B=intersect(B,H);const n=unionCount(B,m);if(n!==count){count=n;steps.push([p,B.length,n.toString()]);}if(!B.length)break;}
 return {m,p:all.length,n:count.toString(),steps,B,all};
}let V=[];for(const p of primes(1261)){
 const R=Array(p).fill(0n); O.forEach((w,i)=>{const bad=new Set(w.map(o=>(p-o%p)%p));for(let r=0;r<p;r++)if(!bad.has(r))R[r]|=1n<<BigInt(i);});
 const H=reduce(R.map((_,r)=>Array.from({length:7},(_,j)=>R[(r+60060*j)%p])).filter(h=>h.every(Boolean)));if(H.length)V.push({p,H});
}V.sort((a,b)=>a.H.length-b.H.length);
let out=[],num=0;function meets(A,B){for(let i=0;i<7;i++)if(!(A[i]&B[i]))return false;return true;}
for(let i=0;i<V.length-2;i++)for(let j=i+1;j<V.length-1;j++){
 const h=intersect(V[i].H,V[j].H);if(!h.length)throw Error('pair');for(let k=j+1;k<V.length;k++){num++;if(!h.some(a=>V[k].H.some(b=>meets(a,b))))out.push([V[i].p,V[j].p,V[k].p].sort((a,b)=>a-b));}
}
return {out,num,cert:out.map(t=>{const [A,B,C]=t.map(p=>V.find(v=>v.p===p).H);const zero=A.flatMap(a=>B.flatMap(b=>C.map(c=>a.reduce((s,x,j)=>s+((x&b[j]&c[j])?0:1<<j),0))));let m=[];for(let s=1;s<128;s++)if(zero.every(x=>x&s))m.push(s);m.sort((a,b)=>pc(a)-pc(b)||a-b);return [t,[A.length,B.length,C.length],[...new Set(zero)],m.filter(s=>pc(s)===pc(m[0]))]})};}

const result=census7(O);
if(JSON.stringify(result)!=='{"out":[[199,241,263]],"num":644956,"cert":[[[199,241,263],[1,2,1],[8,1],[9]]]}')throw Error('seven-return census');
```
