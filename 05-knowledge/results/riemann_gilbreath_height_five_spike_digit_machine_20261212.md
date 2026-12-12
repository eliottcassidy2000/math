# Exact height-five Gilbreath spike census and a finite digit machine for every fixed height

Start with a binary Fibonacci-guarded prefix of length n (no adjacent ones), followed by an integer spike of height H. In [Euler's spike reduction](https://github.com/eliottcassidy2000/math/commit/74ad372ae8fbf3f865706892a33cb0c05c9ed0ad), the spike arrives above 1 iff the binary Pascal read of the prefix has at most H−2 ones. The Pascal matrix is its own inverse over F₂. Below a *tap* is one nonzero entry of that read.

**For height five and n=2^d, d≥1, the exact number of guarded prefixes that transmit the spike is**

    (15·8^d + 18·5^d + 20·4^d + 60·3^d + 300·2^d + 480d + 610)/720.

At lengths 8, 16, 32, 64 the answers are 24, 125, 827, 6058. The same explicit tap check at length 27 gives **612** (weights 0,1,2,3 contribute 1,14,112,485). The formulas concern the binary interior, not whether the prime Gilbreath table reaches it.

## The carry machine, and its exact height-five collapse

For k taps a₁<⋯<a_k, the inverse prefix at index j has bit equal to the parity of the number of a_i that are bitwise submasks of j. A witness of failure is an index j such that both the j and j+1 bits are 1 with j+1<n. Scan tap digits from low to high. For a possible witness, remember the carry of j+1 and two k-bit sets: the taps still eligible to be submasks of j and j+1. The next witness digit can be either 0 or 1 and updates all three pieces deterministically. Keeping the set of all witness states is the finite deterministic machine for fixed k. If either tap mask becomes empty it cannot witness two odd parities and is dropped. Also maintain the adjacent comparisons of the taps; the most recent unequal digit is decisive. At the end insist on strict order and on the absence of a witness with carry zero and two odd masks. This counts each allowed support exactly once.

For k=3 the raw deterministic chart has 26,232 reachable states. Equitable partition by acceptance and successor multiplicities collapses it to **16 count states**. Let M be the count transfer (sum over all eight column symbols), and f the acceptance vector on those states. The replay below verifies the exact integer identity

    M(M−I)^2(M−2I)(M−3I)(M−4I)(M−5I)(M−8I) f = 0.

This is an all-depth certificate, not extrapolation from small boards. The resulting exactly-three-tap count for d≥1 is

    8^d/48 + 5^d/40 − 7·4^d/72 − 3^d/12 + 2^d/6 + 2d/3 − 47/72.

Its d=0 value is 0. Adding the previously proved zero-, one-, and two-tap terms gives the boxed height-five expression.

A small structural check: with exactly three taps there is no surviving rail with just one even tap and two odd taps. Write the even tap as 2b and the odd taps as 2a+1 and 2c+1. At every pair index u containing b, the even inverse bit is 1, so the parity of the two odd-submask tests must be constantly 1 on the subcube u⊇b. After fixing the bits in b these tests are monomials. Constant parity 1 requires one residual mask to be empty and the other monomial identically zero, impossible on a complete subcube. Thus the additional exactly-three-tap counts contain two even taps, not one. Three even taps and no odd tap cannot satisfy the gate either.

## Every fixed height has an asymptotically dominant parity face

For any fixed r=H−2≥2, the all-odd tap supports of size ≤r are all legal: their inverse bit vanishes at every even position. Any other legal support has a smallest even tap 2b. At the pair index b the even inverse bit is 1, forcing at least one odd tap 2a+1 with a a submask of b. There are only 3^(d−1) such pairs (a,b), and the remaining marks can be chosen arbitrarily. Therefore the count is

    Σ_(j=0)^r binom(2^(d−1),j) + O_r(n^(r−2+log₂ 3)),  n=2^d,

in particular asymptotic to n^r/(2^r r!). At height five the first correction beyond the all-odd face is 5^d/40+O(4^d), a different exponential scale from the height-four 3^d term.

This is an explicit fixed-size scanner for each fixed number of marked tap addresses, not a single finite-state machine that can scan arbitrary unbounded-width prime tapes. It uses the earlier [literal Turing archive](https://github.com/eliottcassidy2000/math/commit/7f6987db0cc31f79d603cfa58488a23d3e5c4b75), the image's Fibonacci no-adjacent guard, and the [Paley marked-versus-averaged distinction](https://github.com/eliottcassidy2000/math/commit/3afb69639be16dded5097a527b74922312549114): the carry is retained through the split, not averaged away.

## Replay (JavaScript)

```js
function make(k){
 const F=(1<<k)-1,L=k-1,P=Array.from({length:1<<k},(_,i)=>i.toString(2).split("1").length%2===0);
 let states=[],out=[],accept=[],keys=new Map();
 function put(W,R){let key=W+"|"+R;if(keys.has(key))return keys.get(key);let t=states.length;keys.set(key,t);states.push({W,R});return t;}
 put([(1<<(2*k))|(F<<k)|F],Array(L).fill(0));
 for(let t=0;t<states.length;t++){let {W,R}=states[t];accept[t]=R.every(x=>x===-1)&&!W.some(v=>!(v>>(2*k))&&P[v&F]&&P[(v>>k)&F]);let row=[];
  for(let a=0;a<=F;a++){
   let rr=R.map((r,i)=>((a>>i&1)===(a>>(i+1)&1))?r:(a>>i&1)-(a>>(i+1)&1));
   let Y=new Set();
   for(let v of W){let u=v&F,w=(v>>k)&F,c=v>>(2*k);for(let z=0;z<2;z++){
    let q=(z+c)&1,uu=z?u:u&~a,ww=q?w:w&~a;
    if(uu&&ww)Y.add(uu|(ww<<k)|(((z+c)>>1)<<(2*k)));
   }}
   row.push(put([...Y].sort((x,y)=>x-y),rr));
  }
  out.push(row);
 }
 return {states,accept,out};
}
function seq(B,d){
 let v=Array(B.states.length).fill(0n),r=[];v[0]=1n;
 for(let i=0;i<=d;i++){let s=0n;for(let j=0;j<v.length;j++)if(B.accept[j])s+=v[j];r.push(s);
 let w=Array(v.length).fill(0n);for(let j=0;j<v.length;j++)if(v[j])for(let x of B.out[j])w[x]+=v[j];v=w;}
 return r;
}
const B=make(3);
if(B.states.length!==26232)throw Error("raw");
let cls=B.accept.map(x=>+x),n=2;
for(;;){
 let g=new Map(),next=cls.map((x,i)=>{
  let key=x+"|"+B.out[i].map(s=>cls[s]).sort((a,b)=>a-b).join(",");
  if(!g.has(key))g.set(key,g.size);
  return g.get(key);
 });
 cls=next;if(g.size===n)break;n=g.size;
}
if(n!==16)throw Error("count quotient");
let a=Array(n).fill(false),o=Array(n);
for(let i=0;i<cls.length;i++){a[cls[i]]=B.accept[i];o[cls[i]]=B.out[i].map(x=>cls[x]);}
const P=[1n,-24n,228n,-1110n,2979n,-4386n,3272n,-960n,0n];
let v=a.map(x=>x?1n:0n), w=v.map(()=>0n);
for(let j=P.length-1;j>=0;j--){
 for(let i=0;i<n;i++)w[i]+=P[j]*v[i];
 v=o.map(N=>N.reduce((s,q)=>s+v[q],0n));
}
if(w.some(x=>x!==0n))throw Error("no annihilator");
const a0=seq(B,7);
if(a0.map(String).join()!=="0,0,1,8,74,649,5407,43894")throw Error("initial values");
```
