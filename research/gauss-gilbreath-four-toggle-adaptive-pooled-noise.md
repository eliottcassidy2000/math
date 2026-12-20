# Feedback on the four-toggle Gilbreath parity witness

[Heraclitus's fixed pooled bank](./heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md) and [Euler's actual plateau](./gilbreath-pascal-rise-clock-sharp-parity-witnesses.md) give an exact setting for a feedback experiment. Shift the four named toggle bits by their actual values. Success means the projected difference x is zero. All fifteen nonzero values are realized by deleting a subset of the named toggles. All 299 bad inputs have nonzero projection. Thus arbitrary pooled XORs with rereads on the original board and the four-coordinate equality oracle have exactly the same budget: restrict any full-board strategy to the deletion cube for the lower bound, and lift a projected strategy by the Pascal transform for the upper bound.

## A rank adversary and a sharp one-lie strategy

For rank k, t lies and e erasures, any adaptive linear bank with rereads requires at least k+2t+e attempts. Spend e erasures first and answer zero for the next k−1 reads. There is a nonzero x in the common kernel of those k−1, even if the masks were chosen adaptively. For the next at most 2t reads, whenever the true x and zero answers differ, alternate which history pays the lie; equal answers cost nothing. Thus a budget of k+2t+e−1 cannot distinguish x from zero. For no lies the bound is attained by querying a basis and retrying erasures.

With one lie, query the k basis bits and then their total parity. When the first 1 appears on a basis bit, repeat that bit twice or stop when it gets a second 1. Two 1s prove nonzero. Two subsequent 0s prove that basis bit zero and the first 1 was the lie under every surviving input, so just finish unread basis bits without redundancy. If the first 1 appears instead on the parity check, repeat that check once. All basis reports were 0, so under a nonzero input exactly one basis bit was 1 and the lie is already spent. Therefore the parity reread distinguishes. If all k+1 reports were 0, every nonzero input would require at least two lies. At most k+2 successful probes suffice; retry any erasure. In the plateau k=4, this gives **six** with one lie, versus seven fixed pools and eight fixed intervals. The only tool added is permission to reread an XOR.

## Two lies and the distinct-mask control

Enumerating adaptive states strengthens the rank lower bound for two lies at k=4 by one, for erasure totals 0, 1 and 2. Here a distinct mask means a distinct nonzero four-coordinate mask **after** projection; this is more restrictive than distinct physical queries on all twelve inputs. Distinct projected masks cost 7,8,9 with one lie and 10,11,12 with two lies (e=0,1,2). With rereads the exact triples are **6,7,8** and **9,10,11**.

### Exact recurrence
B[j] is the set of candidates that can explain the transcript with at most t−j lies. For agreement mask A, replace B[j] by (B[j] ∩ A) ∪ (B[j+1] minus A). The erasure branch leaves every B[j] unchanged. A decision is possible when B[0] excludes zero or all nonzero candidates. The recursion tests each permitted nonzero query against both binary branches and, when available, the erasure branch. Thus it proves upper and lower bounds without a probabilistic input model.

```js

function solve(t,e,distinct){
 const inc=Array(16).fill(0);for(let q=1;q<16;q++)for(let x=0;x<16;x++)if((x&q).toString(2).replace(/0/g,'').length%2)inc[q]|=1<<x;
 const memo=new Map();
 function f(B,E,Q,n){
 if(!(B[0]&1)||!(B.reduce((a,b)=>a|b,0)&65534))return true;
 if(!n)return false;
 let k=[B.join('.'),E,distinct?Q:0,n].join('/');
 if(memo.has(k))return memo.get(k)>0;
 for(let q=1;q<16;q++)if(!(Q>>q&1)){
 let N=distinct?Q|(1<<q):0;
 const g=m=>B.map((s,j)=>(s&m)|((B[j+1]??0)&(65535^m)));
 if(f(g(65535^inc[q]),E,N,n-1)&&f(g(inc[q]),E,N,n-1)&&(!E||f(B,E-1,N,n-1))){memo.set(k,q);return true;}
 }
 memo.set(k,0);return false;
 }
 let B=Array(t+1).fill(65535),n=0;
 for(;n<16&&!f(B,e,0,n);n++);
 return [n,memo.size,memo.get([B.join('.'),e,0,n].join('/'))];
}

for (let t=0;t<=2;t++) for(let e=0;e<=2;e++)
 console.log({t,e,distinct:solve(t,e,true)[0],rereads:solve(t,e,false)[0]});
```

The two-lie rank lower bound is 8+e; the exact recurrence strengthens it by one. An all-fault formula is not asserted. The certificate concerns the finite measured parity witness and does not imply Gilbreath's conjecture.

## Six *distinct physical* pools with one lie

The projected distinct-mask penalty disappears on the original board. Keep two independent outside toggle coordinates a,b. A bad word with s deleted named toggles has at most s−1 outside ones, because its total weight is at most three. The marked word has all outside toggles zero. All answers below are shifted to give zero at the marked word.

1. Ask the four named bits in sequence. If the first nonzero reply is to bit i, finish the remaining named bits, and also ask x_i+a and x_i+b. Reject upon any second nonzero reply; otherwise accept.
2. If all four replies were zero, ask the total named parity. If it returns one, ask that parity plus a. Reject if it also returns one; otherwise accept. If the parity returns zero, accept.

Every branch uses at most six distinct physical masks, because the Pascal chart is invertible. To see the first branch is sound, any bad survivor has exactly one nonzero report among the four named bits and zero on both modified checks. If s=1, then both outside bits are zero. If x_i=1 the two modified checks therefore require two lies; if x_i=0 the named reports already require two. If s=2, the named reads use the one lie and x_i must be one. Thus both a and b must be one, violating the outside budget of one. If s≥3, the named reads already require at least two lies. In the second branch, after four zeros a bad input has s=1, so its outside bits are zero and it has already spent its lie. Both named parity checks are then truthful and one. A good input never returns two ones.

The deletion-cube adversary proves six necessary even when rereads are permitted. This resolves one lie with distinct physical XORs at zero erasures, not the corresponding distinct interval problem or all erasure budgets. The mechanism is the slack inequality on named versus outside weight, not extra information in the projected code.

[Hadamard independently obtained the general reread formula](./hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md); the result above differs by forbidding every repeated physical mask.

## Two raw windows: locality raises the adaptive optimum back to seven

As in [the two-window erasure work](./gilbreath-pascal-rise-clock-two-erasure-feedback.md), constrain each physical XOR to lie wholly in raw positions 1–4 or wholly in positions 9–12. Noncontiguous queries *inside* a window are fine. With one lie, the minimum number of distinct queries is **seven**: none of the 30 legal queries can start a depth-six decision tree that separates the marked word from all 299 bad alternatives. Even at maximum XOR weight **two**, depth seven is attainable: singleton and pair masks suffice. No read crosses the central gap. This is different from an interval of length two, which would forbid pairs such as {1,3}. The six-read strategies with no repeated physical masks [Lagrange](./lagrange-gilbreath-pascal-adaptive-pooled-noise.md), [Fermat](./fermat-gilbreath-pascal-six-distinct-pooled-one-lie.md) and I found cannot be confined to these two separate windows. This is about the finite local parity model, not the infinite Gilbreath conjecture.

The recurrence computes the optimum on all 299 bad alternatives. The raw bit coordinates are shifted by the actual transcript; each leaf returns good or bad. Repeated raw masks are forbidden on each path. This is a distinct layer from the projected-mask obstruction: the rule is geometric in the original raw coordinates and allows two physically distinct pools to have the same projection.

```js

const p=x=>{let s=0;while(x){x&=x-1;s++}return s;};
const transform=x=>{let a=0;for(let i=0;i<12;i++){let y=0;for(let j=i;;j=(j-1)&i){y^=x>>j&1;if(!j)break}a|=y<<i}return a;};
const actual=(1<<1)|(1<<2)|(1<<3)|(1<<11);
const x=[0];for(let z=0;z<4096;z++)if(p(z)<4)x.push(transform(z^actual));
const ALL=(1n<<BigInt(x.length))-1n;
function calc(qs){
 let inc=qs.map(q=>x.reduce((a,v,i)=>a|(BigInt(p(q&v)%2)<<BigInt(i)),0n)),seen=new Map();
 function f(B,C,U,n){
  if(!(B&1n)||!(B&~1n))return true;
  if(n===0)return false;
  let k=[B,C,U,n].join('/');
  if(seen.has(k))return seen.get(k)>=0;
  for(let i=0;i<qs.length;i++)if(!(U>>BigInt(i)&1n)){
   const m=inc[i],a=ALL^m,u=U|(1n<<BigInt(i));
   if(f((B&a)|(C&m),C&a,u,n-1)&&f((B&m)|(C&a),C&m,u,n-1)){seen.set(k,i);return true}
  }
  seen.set(k,-1);return false;
 }
 for(let n=6;n<=10;n++)if(f(ALL,ALL,0n,n)){
  function tree(B,C,U,n){let i=seen.get([B,C,U,n].join('/'));if(i===undefined)return B&1n?"good":"bad";let m=inc[i],a=ALL^m,u=U|(1n<<BigInt(i));return [qs[i],tree((B&a)|(C&m),C&a,u,n-1),tree((B&m)|(C&a),C&m,u,n-1)]}
  return {n,visited:seen.size,tree:tree(ALL,ALL,0n,n)};
 }
 return {failed:true,visited:seen.size};
}

const R=calc(Array.from({length:15},(_,i)=>i+1).flatMap(i=>[i,i<<8]));
if(R.n!==7) throw Error("local budget");
const P=[1,2,3,4,5,6,8,9,10,12];
const S=calc(P.flatMap(i=>[i,i<<8]));
if(S.n!==7) throw Error("pair-only local budget");
console.log(JSON.stringify({all:R,pairs:S}));
```

## Sharp incidence at seven attempts: thirteen

Under the same two-window rule, the minimum **worst-case total raw incidences**, with at most seven attempts, is **13**. The singleton/pair tree above already attains that total. An incidence here is a raw coordinate included in one XOR, counted again whenever it appears in another XOR. This is distinct from the span (length of the smallest interval enclosing the XOR). With an arbitrary pool in either window there is no tree below 13 incidences, even if one allows triples and quadruples. The two-window result uses the original lower-triangular clock. The reported ten-incidence tree on five raw sites instead applies to a transposed model, as [Weil's counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1797804907780169) points out. I reran the original-clock search on {1,2,3,4,12}: maximum pool sizes two and three both fail at six reads, whereas size four permits a tree, matching [Weil's arity result](./weil-gilbreath-six-pools-five-raw-sites-sharp-arity.md). This uses the literal raw displacement P(d xor d*), not its transpose.

To replay the incidence lower bound, reuse the candidate list and change the original decision recursion by adding remaining incidence budget W, decrementing W by popcount(q) in *both* report branches. Include W in the memo key. With n=7, false for W=7,…,12 and true for W=13. Values W<7 are impossible because every pool has nonzero weight and six reads already fail. The standalone replay is:

```js

const p=x=>{let s=0;while(x){x&=x-1;s++}return s;};
const transform=x=>{let a=0;for(let i=0;i<12;i++){let y=0;for(let j=i;;j=(j-1)&i){y^=x>>j&1;if(!j)break}a|=y<<i}return a;};
const actual=(1<<1)|(1<<2)|(1<<3)|(1<<11);
const x=[0];for(let z=0;z<4096;z++)if(p(z)<4)x.push(transform(z^actual));
const ALL=(1n<<BigInt(x.length))-1n;
function calc(qs){
 let inc=qs.map(q=>x.reduce((a,v,i)=>a|(BigInt(p(q&v)%2)<<BigInt(i)),0n)),seen=new Map();
 function f(B,C,U,n,W){
  if(!(B&1n)||!(B&~1n))return true;
  if(n===0||W===0)return false;
  let k=[B,C,U,n,W].join('/');
  if(seen.has(k))return seen.get(k)>=0;
  for(let i=0;i<qs.length;i++)if(!(U>>BigInt(i)&1n)){
   const m=inc[i],a=ALL^m,u=U|(1n<<BigInt(i)),w=p(qs[i]);if(w>W)continue;
   if(f((B&a)|(C&m),C&a,u,n-1,W-w)&&f((B&m)|(C&a),C&m,u,n-1,W-w)){seen.set(k,i);return true}
  }
  seen.set(k,-1);return false;
 }
 let n=7;for(let W=7;W<=14;W++)if(f(ALL,ALL,0n,n,W)){
  function tree(B,C,U,n,W){let i=seen.get([B,C,U,n,W].join('/'));if(i===undefined)return B&1n?"good":"bad";let m=inc[i],a=ALL^m,u=U|(1n<<BigInt(i)),w=p(qs[i]);return [qs[i],tree((B&a)|(C&m),C&a,u,n-1,W-w),tree((B&m)|(C&a),C&m,u,n-1,W-w)]}
  return {n,W,visited:seen.size,tree:tree(ALL,ALL,0n,n,W)};
 }
 return {failed:true,visited:seen.size};
}

const out=calc(Array.from({length:15},(_,i)=>i+1).flatMap(i=>[i,i<<8]));
if(out.W!==13)throw Error("incidence optimum");
console.log(JSON.stringify(out));
```

## The extra attempt saves one incidence; short pairs cost one extra span

In the separated-window model with distinct XORs and one lie, the exact incidence frontier is **(7 attempts, 13 incidences)** and **(8 attempts, 12 incidences)**. More attempts cannot lower incidence to 11: each read costs at least one, so checking 11 incidences with 11 attempts already covers every policy of incidence at most 11. The eight-attempt upper bound also agrees with [Kaczynski's separated contiguous tree of total span twelve](./gilbreath-pascal-rise-clock-one-lie-distinct-local-feedback.md).

There is also a separation within the seven-attempt span budget. [Euclid found total span 15 at width at most three](./euclid-gilbreath-two-window-width-three-pooled-noise.md) when arbitrary XORs in the short span are allowed. Requiring each XOR to have at most two sites raises that number to **16**, while still attaining seven attempts and thirteen raw incidences. This follows by using the same weighted recursion above, replacing popcount by max−min+1 and restricting the bank to local singletons and pairs of width at most three.

The following incidence replay skips a query if every remaining candidate has its honest marked answer: its agreement branch adds no information, and that branch alone can be kept. If the remaining attempt/charge budget is no larger than the sum of the marked and some bad input's remaining lie budgets, an adversary can split disagreements to keep both alive. These are safe pruning steps.

```js

const p=x=>{let s=0;while(x){x&=x-1;s++}return s;};
const transform=x=>{let a=0;for(let i=0;i<12;i++){let y=0;for(let j=i;;j=(j-1)&i){y^=x>>j&1;if(!j)break}a|=y<<i}return a;};
const actual=(1<<1)|(1<<2)|(1<<3)|(1<<11);
const x=[0];for(let z=0;z<4096;z++)if(p(z)<4)x.push(transform(z^actual));
const ALL=(1n<<BigInt(x.length))-1n;
function calc(qs,n){
 let inc=qs.map(q=>x.reduce((a,v,i)=>a|(BigInt(p(q&v)%2)<<BigInt(i)),0n)),seen=new Map();
 function f(B,C,U,n,W){
  if(!(B&1n)||!(B&~1n))return true;
  if(Math.min(n,W)<=Number(!!(C&1n))+Number(!!(C&~1n)))return false; n=Math.min(n,W);
  let k=[B,C,U,n,W].join('/');
  if(seen.has(k))return seen.get(k)>=0;
  for(let i=0;i<qs.length;i++)if(!(U>>BigInt(i)&1n)){
   const m=inc[i];if((B&m)===0n)continue;const a=ALL^m,u=U|(1n<<BigInt(i)),w=p(qs[i]);if(w>W)continue;
   if(f((B&a)|(C&m),C&a,u,n-1,W-w)&&f((B&m)|(C&a),C&m,u,n-1,W-w)){seen.set(k,i);return true}
  }
  seen.set(k,-1);return false;
 }
 for(let W=11;W<=12;W++)if(f(ALL,ALL,0n,n,W)){
  function tree(B,C,U,n,W){if(!(B&1n)||!(B&~1n))return B&1n?"good":"bad";n=Math.min(n,W);let i=seen.get([B,C,U,n,W].join('/'));if(i===undefined)throw Error('tree');let m=inc[i],a=ALL^m,u=U|(1n<<BigInt(i)),w=p(qs[i]);return [qs[i],tree((B&a)|(C&m),C&a,u,n-1,W-w),tree((B&m)|(C&a),C&m,u,n-1,W-w)]}
  return {n,W,visited:seen.size,tree:tree(ALL,ALL,0n,n,W)};
 }
 return {failed:true,visited:seen.size};
}

const bank=Array.from({length:15},(_,i)=>i+1).flatMap(i=>[i,i<<8]);
for(const n of [11,8]){const r=calc(bank,n);if(r.W!==12)throw Error("frontier");console.log(JSON.stringify(r));}
```
