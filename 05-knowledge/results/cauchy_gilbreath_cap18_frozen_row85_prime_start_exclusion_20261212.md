# The shifted cap-18 witnesses cannot start below 9.38·10^38 in actual primes

[Erdős's shifted-row-85 witness](https://github.com/eliottcassidy2000/math/commit/d2e06f765bda23179c813f21bb5ffa4423c87be0) shows that the residue model supports a height-six apex at depth 163, with a marked depth-158 frozen anchor. Both words are admissible modulo every individual prime. Nonetheless, their necessary starting residue classes do **not** meet below the following bounds:

| Word terminal depth | No actual prime start below |
|--:|--:|
| 163 | 938307050875255771171487269903108794923 |
| 158 | 938307050875255771171487269903108794941 |

In particular all extensions preserving that marked anchor, anywhere in its enumerated frozen family, are excluded as prime runs below the second bound minus 126. Indeed the frozen family extends through at most depth 165, at most seven more ordinary gaps of size at most 18 before the anchor. These are results for the literal words or the marked frozen family. They do **not** exclude the general shifted-row-85 branch, and allow larger starts.

## Sieve the progression index, not the starting prime

Write the integer marked offsets as o_i. If the start t is greater than the prime p and all marked points are prime, t mod p must avoid every class −o_i mod p. The direct small-start check handles the other possibility. For each word exactly the first eighteen primes, through 61, individually allow only one class. The CRT combines them into
```
t = y + R k, R = 117288381359406970983270,
y = 3305327269903108794923 at 163,
y = 3305327269903108794941 at 158.
```
Convert each other prime restriction to a set of allowed k residues by inverting R mod p. Applying the seven strongest remaining primes first gives 31,104 periodic k classes at depth 163 and 69,120 at depth 158. Scan their arithmetic progressions for 0≤k<8·10^15 and test the other primes. The two scans visit 11,264,930 and 25,033,200 indices, respectively, with **zero survivors**. The bounds are exactly y+R·8·10^15. This last pass uses exact integer indices below 2^53; the large CRT modulus and start bounds use BigInt.

No unbounded prime-pattern assumption enters: this excludes even simultaneous primality of the marked sites, which is weaker than the consecutive-prime condition. The broader shifted-row-85 census remains incomplete.

## Replay

```js
const W=["91999899723756799659967356337695169516359675949516959675345754573659961596375631569316329937327653153673989334951875121299759498733572751875721354579239349578793297","199989972375679965996735633769516951635967594951695967534575457365996159637563156931632993732765315367398933495187512129975949873357275187572135457923934957879"];
const P=[];for(let p=2;p<=2200;p++)if(P.every(q=>p%q))P.push(p);
const sum=(w)=>{const of=[0];for(let g of w)of.push(of.at(-1)+2*+g);return of;};
const setNot=(f,p)=>{const x=new Set(f.map(v=>(p-v%p)%p));return Array.from({length:p},(_,r)=>r).filter(r=>!x.has(r));};
const inv=(x,p)=>{x=Number(x%BigInt(p));for(let y=1;y<p;y++)if(x*y%p===1)return y;throw Error("inverse");};
const out=[],K=8_000_000_000_000_000;
for(const w of W){
 const o=sum(w),C=P.filter(p=>p<=o.length).map(p=>[p,setNot(o,p)]);
 if(C.some(([p,S])=>!S.length))throw Error("not admissible");
 for(const p of P.filter(p=>p<=Math.max(...C.map(x=>x[0])))){
  if(o.every(x=>P.every(q=>q*q>p+x||q===p+x||(p+x)%q)))throw Error("small prime realization");
 }
 let y=0n,R=1n;
 for(const [p,S] of C)if(S.length===1){
  const q=BigInt(p);y+=R*BigInt(((S[0]-Number(y%q)+p)*inv(R,p))%p);R*=q;
 }
 const H=C.filter(([_,S])=>S.length>1).map(([p,S])=>{
  const h=new Uint8Array(p), r=Number(y%BigInt(p)), f=inv(R,p);
  for(const a of S)h[(a+p-r)*f%p]=1;
  return {p,h,n:S.length};
 }).sort((a,b)=>a.n*b.p-b.n*a.p||a.p-b.p);
 const B=H.slice(0,7),Remainder=H.slice(7);
 let nodes=[0],M=1;
 for(const {p,h} of B){
  const m=M,f=inv(BigInt(M),p),q=[];
  for(const k of nodes)for(let r=0;r<p;r++)if(h[r])q.push(k+m*((r+p-k%p)*f%p));
  nodes=q;M*=p;
 }
 if(!Number.isSafeInteger(K+M))throw Error("inexact number");
 let hits=[], scanned=0;
 for(const k of nodes)for(let x=k;x<K;x+=M){
  scanned++;if(Remainder.every(({p,h})=>h[x%p]))hits.push(x);
 }
 let a=[...w].map(Number), row85;
 for(let d=0;a.length>1;d++){
  if(d===85)row85=a.slice();
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 }
 if(a[0]!==6||!row85.includes(7)||row85.some(z=>z!==1&&z!==7))throw Error("wrong marked word");
 out.push({T:w.length-1, y:String(y),R:String(R),base:B.map(x=>x.p),nodes:nodes.length,scanned,hits,lower:String(y+R*BigInt(K))});
}
if(out.some(x=>x.hits.length)||String(out.map(x=>x.scanned))!=="11264930,25033200")throw Error("sieve outcome");
console.log(out);
```
