# A delayed cross anchor is necessary at the 64-site matched Gray panel

Use the prescribed two matched reflected Gray cycles on 32 vertices each in the initial batch. The exact worst-case extra cost in two repair batches is **7**: three within-layer chords, then four conditional reads. If a cross-layer comparison is required in the first repair batch, **7 is impossible**. Thus the timing of the shared sign read is not just a choice of coordinates. This complements the [32-site eight-cycle certificate](https://github.com/eliottcassidy2000/math/blob/b30a2992fe13c9215cbb781ba5fb37333de0d31b/research/gilbreath-gray-32-exact-two-repair-batches.md) and the [even-depth sharp construction](https://github.com/eliottcassidy2000/math/blob/30a4353d5d849576bbcb5da412f04239e35c7176/research/gilbreath-reflected-gray-two-repair-batches-sharp-even-depth.md). Here the layer has odd binary depth.

## Model and interval lower bound

The failed cycle identifies the bad layer and proves the single lie is already spent. Take cyclic Gray-position labels 0 through 31, and let t denote the faulty edge from t to t+1 cyclically. Up to fixed offsets known from the opening transcripts, a fresh bad-layer chord C(a,b) returns [a <= t < b]; a matching-layer read X(p) returns z XOR [t < p] for an unknown relative sign z. A good-layer comparison is constant. The opposite failed layer has the same menu by symmetry. If both cycles are clean, the lie has not yet been certified spent; the construction may use three distinct matching reads and majority for the relative sign. No single cycle error could make both transcripts clean.

At least one matching read is needed on each bad branch. When fixing the answer of the first matching read, all suspects remain possible, and all other relevant reads are intervals. A batch of k intervals cuts the cyclic candidate order at at most 2k places, also after restriction to a subset. With a budget of six physical reads the effective widths have sum at most five, so the maximum product is 24 (or at most 10 with an empty effective batch), strictly below 32. This is the [interval-signature argument](https://github.com/eliottcassidy2000/math/blob/31a75d20ef49f6383d45a66340ac7b10cd8bc6f9/research/gilbreath-gray-balanced-first-batch-strict-parity-surcharge.md) with the one cross-anchor charge.

## Seven is attainable by learning the block before the sign

First ask the three bad-layer chords C(0,15), C(4,27), C(10,21). The table gives the entire follow-up bank, with endpoints in Gray order.

| Suspect positions | Four final reads |
|---|---|
| 0–3 | X(0), C(1,6), C(2,5), C(0,3) |
| 4–9 | X(5), X(7), C(6,9), C(8,11) |
| 10–14 | X(11), X(12), X(14), C(2,13) |
| 15–20 | X(17), C(16,19), X(20), C(13,18) |
| 21–26 | X(23), C(22,25), X(26), C(7,24) |
| 27–31 | X(0), C(28,31), C(2,29), C(1,30) |

Every actual chord joins Gray labels differing in one bit, avoids the opening cycle edges, and is not repeated. The final raw signatures separate both the fault and relative sign, without any within-batch dependence.

## Forcing a first-repair cross costs at least one more

Fix any first-batch X(a) and condition on one outcome. The full 32-position uncertainty is still present. Let k be the number of other first-batch reads and b the final allowance. At total at most seven the capacity bound forces k in {2,3,4}, with b <= 6-k. A cross to another position normalizes to the interval with endpoints a and that position; legal within-layer chords are just the Gray-cube edges excluding cycle edges. Rereads of the initial cycle or the anchor are unnecessary at a spent-lie branch, but their potential information must not be silently discarded: the initially read **bad** cycle edges are available point tests! For edge (i,i+1) this is the length-one interval, and the closing edge tests singleton {31}. The exhaustive early-anchor test below includes them. Good-layer rereads are constant. For a final signature bucket, choose two still-confused fault positions; any successful remaining bank contains a query separating them, so the final exhaustive recursion can insist on such a query next without restricting simultaneous banks.

The two comparison coordinates are kept distinct, like the [marked dyadic erasure atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-comparison-generalized-erasure-weights.md) keeps the named physical response. This result reconstructs a fixed parity tape given a spent lie; it does not prove long-run exclusion or a bound on integer prime gaps.

## Executable certificate

```js
function check(L, data) {
 const g=i=>i^(i>>1), test=(q,t,z)=>q[0]==="X"?z^Number(t<q[1]):Number(q[1]<=t&&t<q[2]);
 function legal(q){
  if(q[0]==="X"){if(q.length!==2||q[1]<0||q[1]>=L)throw Error("cross");return;}
  const [,u,v]=q,d=g(u)^g(v);
  if(u<0||v>=L||v-u<2||v-u===L-1||!d||(d&(d-1)))throw Error("chord");
 }
 const opened=new Map(), nmax=data.first.length+Math.max(...data.cases.map(c=>c[1].length));
 data.first.forEach(legal);
 for(let t=0;t<L;t++)for(let z=0;z<2;z++){
   const h=data.first.map(q=>test(q,t,z)).join("");
   if(!opened.has(h))opened.set(h,[]);
   opened.get(h).push([t,z]);
 }
 for(const B of opened.values()){
   const S=[...new Set(B.map(x=>x[0]))].sort((a,b)=>a-b);
   const c=data.cases.find(c=>String(c[0])===String(S));
   if(!c)throw Error("missing branch");
   const full=[...data.first,...c[1]];
   full.forEach(legal);
   if(new Set(full.map(q=>String(q))).size!==full.length)throw Error("reread");
   const codes=new Set(B.map(([t,z])=>c[1].map(q=>test(q,t,z)).join("")));
   if(codes.size!==B.length)throw Error("alias");
 }
 return {sites:2*L,states:2*L,repair:nmax};
}
console.log(check(32,{"first":[["C",0,15],["C",4,27],["C",10,21]],"cases":[[[10,11,12,13,14],[["X",11],["X",12],["X",14],["C",2,13]]],[[4,5,6,7,8,9],[["X",5],["X",7],["C",6,9],["C",8,11]]],[[0,1,2,3],[["X",0],["C",1,6],["C",2,5],["C",0,3]]],[[15,16,17,18,19,20],[["X",17],["C",16,19],["X",20],["C",13,18]]],[[21,22,23,24,25,26],[["X",23],["C",22,25],["X",26],["C",7,24]]],[[27,28,29,30,31],[["X",0],["C",28,31],["C",2,29],["C",1,30]]]]}));
function verify32() {
  const L=32, gray=i=>i^(i>>1), one=i=>1n<<BigInt(i), mask=(a,b)=>(one(Math.max(a,b))-one(Math.min(a,b))), all=one(L)-1n;
  const base=[];
  for(let a=0;a<L;a++)for(let b=a+1;b<L;b++){
    const d=gray(a)^gray(b);
    if(!(d&(d-1))) base.push(b-a===L-1 ? one(L-1) : mask(a,b));
  }
  const menus=Array.from({length:L},(_,a)=>[...new Set([...base,...Array.from({length:L},(_,b)=>mask(a,b)).filter(Boolean)])]);
  function pc(x){let p=0;while(x){p++;x&=x-1n;}return p;}
  function split(B,q){const P=[];for(const x of B){const a=x&q,b=x&~q;if(a)P.push(a);if(b)P.push(b);}return P;}
  const cache=new Map();
  function tail(z,budget,a) {
    const id=[z,budget,a].join("/");
    if(cache.has(id))return cache.get(id);
    const n=pc(z), fst=z&-z;
    if(n<=1)return true;
    if(n>2*budget)return false;
    const qs=[...new Set(menus[a].map(m=>{const w=m&z;return w&fst?w^z:w;}).filter(Boolean))];
    function rec(B,b) {
      if(B.length===n)return true;
      if(!b||B.length*(1<<b)<n)return false;
      const x=B.find(w=>w&(w-1n)), u=x&-x, other=x^u, v=other&-other;
      for(const q of qs)if(Boolean(q&u)!==Boolean(q&v)){
        if(rec(split(B,q),b-1))return true;
      }
      return false;
    }
    const ans=rec([z],budget);cache.set(id,ans);return ans;
  }
  const counts=[];
  for(let a=0;a<L;a++)for(const k of [2,3,4]){
    const b=6-k, qs=menus[a];let tested=0,capOK=0;
    function rec(B,j,r) {
      if(B.length+2*r<Math.ceil(L/(2*b)))return false;
      if(!r){
        tested++;
        if(B.some(z=>pc(z)>2*b))return false;
        capOK++;
        return B.every(z=>tail(z,b,a));
      }
      for(let i=j;i<=qs.length-r;i++){
        const C=split(B,qs[i]);
        if(C.length>B.length&&rec(C,i+1,r-1))return true;
      }
      return false;
    }
    if(rec([all],0,k))throw Error("budget seven attained "+JSON.stringify({a,k}));
    counts.push({a,k,tested,capOK});
  }
  return counts.reduce((acc,x)=>{acc.tested+=x.tested;acc.capOK+=x.capOK;return acc;},{tested:0,capOK:0});
}
console.log(verify32()); // capOK: 368; no early-anchor strategy at budget seven
```
