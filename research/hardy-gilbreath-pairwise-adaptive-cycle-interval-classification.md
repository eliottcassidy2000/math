# Sharp pairwise adaptive reads from a cycle and separated OR clauses

The [24-flag finite Gilbreath menu through 6,553,903](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md) has 14 compulsory flags and disjoint OR groups of sizes 2,3,2,3. It takes **26 adaptive XOR reads of at most two flags**, allowing rereads, to classify every repair with one wrong reply. One wrong reply and e erasures cost **26+e** with rereads. With no erasures and no rereads, **27 is exact if the first reads form a complete cycle**. For arbitrary adaptive pairwise strategies with no rereads the bracket is 26–27; the lower bound 27 below does not apply to strategies not starting with a cycle. Hadamard's [26-read no-reread classifier](https://github.com/eliottcassidy2000/math/blob/d33efd0ea0c10d229185b91352a80c41cf6b9a53/research/gilbreath-full-adaptive-classification-no-reread-sensitive-checksum.md) permits larger XORs.

## A cycle produces a circular list of candidate repairs

Put the n flag vertices and one known-zero ground on a cycle. Read its n+1 edges as pairwise XORs. If their parity is even, the replies are honest and recover the assignment. If it is odd, precisely one edge reply is false and all later answers are honest. The n+1 candidate assignments correspond to the faulty edge, in cyclic order. Between consecutive candidates, away from the wrap at ground, precisely the intervening flag flips: two corrected response words differ on just the two adjacent edges. Across ground the difference instead flips all flags. A query between two distinct vertices is the XOR of the true edge replies along an arc. Subtracting that arc's reported XOR yields exactly the test “is the erroneous edge in this arc?”

For any predicate let R be the number of changes of its label around this circular candidate list. The exact number of further pairwise reads, allowing rereads, is
```
ceil(log2(1+R/2)).
```
Every initial adjacent pair with different labels must be separated somewhere. Each arc query can separate at most two initial adjacent pairs, so a depth-d tree can separate at most 2(2^d−1) of them. This proves necessity. For sufficiency, if R>0 then there are R alternating monochromatic runs. Divide them into two odd numbers of consecutive runs, each at most 2(2^(d−1)−1)+1. This is possible whenever R≤2(2^d−1). The first and last run on each side have the same label, so each resulting circular restricted list loses one run, leaving at most 2(2^(d−1)−1) changes. Recurse. Any circular subinterval of a restricted list is the intersection with some arc in the original cycle. For R=0 no read is needed.

## Separate the alternatives with compulsory flags

For c compulsory flags and nonempty disjoint OR groups with largest size b, assume c≥b−1. Order the non-ground vertices by rounds of alternatives, at most one flag per OR group per round, inserting a compulsory separator between rounds; place unused compulsory flags before the rounds. Start the list at ground. The candidates where the compulsory conjunction holds form one ordinary interval in this linear list: each compulsory flag flips just once. No compulsory flip can lie between two points of that interval, so the interval lies in a single gap between compulsory vertices. Each OR group changes at most one flag in that gap. Its truth test there is an interval, and the intersection of the OR truth intervals is again an interval. Thus passing candidates form a single arc (or are all or none) and one pairwise query settles a discrepancy.

The known [odd-pass lower bound](https://github.com/eliottcassidy2000/math/blob/696b1f06e5a60a72cc26e553a2285186c1b4010a/research/hardy-gilbreath-adaptive-full-classification-one-lie-odd-pass-sets.md) is n+2+e even for unrestricted XORs. Retry an erased edge or correction to attain it. The five-million menu similarly costs 9 pairwise reads with one wrong answer and rereads allowed.

This is an ordering effect: put all compulsory flags first, then each OR group contiguously. Start with all compulsory flags zero and with just the first flag of each OR group one. Each group then cuts one hole in the passing interval after the compulsory flips. This gives R=10 for the 24-flag menu and costs **28** reads on that grouped order, compared with 26 on the separating order. The cycle model and its [earlier one-target version](https://github.com/eliottcassidy2000/math/blob/5d31f403355b32c4a7c95926a043282623d95996/research/gilbreath-six-toll-sharp-adaptive-cycle-readout.md) have different acceptance requirements; the arc here can accept a repair that differs from the actual all-on tape.

## No-reread bound for a complete cycle start

If the deciding chord is a previously read cycle edge, split it into two fresh chords through a vertex neither equal nor adjacent to either endpoint. The 25-vertex cycle has such a vertex. This gives 27 reads on the separated order with no repeats.

Conversely every 25-vertex cycle order has two adjacent compulsory vertices: the other 11 vertices, including ground, cannot separate all 14. Choose an odd reply transcript one edge away from the all-one input, with the error on the edge between these compulsory vertices. Its two neighboring error candidates each flip a compulsory flag and fail. One correction query, if it decides, must cut both adjacent boundaries of the passing candidate. The only query with both those boundaries is the repeated cycle edge itself. Hence 26 reads cannot suffice without rereads after a complete cycle. The argument concerns finite named flags, not the prime prefix or the infinite wall.

## Exact replay
```js
const a=(()=>{
function runs(a){return a.reduce((s,v,i)=>s+(v!==a[(i+1)%a.length]),0);}
function formula(a){return Math.ceil(Math.log2(1+runs(a)/2));}
function opt(a){
 const m=a.length,full=(1<<m)-1;
 const pos=a.reduce((s,x,i)=>s|(x<<i),0), intervals=[];
 for(let i=0;i<m;i++)for(let j=1,b=0;j<m;j++){
  b|=1<<((i+j-1)%m);intervals.push(b);
 }
 const memo=new Map();
 function f(s){
  if(!(s&pos)||!(s&~pos))return 0;
  if(memo.has(s))return memo.get(s);
  let d=m;
  for(let t of intervals){
   let x=s&t,y=s&~t;
   if(x&&y)d=Math.min(d,1+Math.max(f(x),f(y)));
  }
  memo.set(s,d);return d;
 }
 return f(full);
}
let checks=0;
for(let m=2;m<=9;m++)for(let z=0;z<1<<m;z++){
 const a=Array.from({length:m},(_,i)=>z>>i&1);
 if(opt(a)!==formula(a))throw Error("tree depth");
 checks++;
}
function check(c,sizes){
 const n=c+sizes.reduce((a,b)=>a+b,0);
 const f=x=>{
  if((x&((1<<c)-1))!==((1<<c)-1))return 0;
  let j=c;
  for(let s of sizes){if(!(x&(((1<<s)-1)<<j)))return 0;j+=s;}
  return 1;
 };
 function tape(z){let a=[f(z)];for(let i=0;i<n;i++)a.push(f(z^=(1<<i)));return a;}
 let z=0,j=c;
 for(let s of sizes){z|=1<<j;j+=s;}
 if(runs(tape(z))!==2*(sizes.length+1))throw Error("sharp path");
 const E=x=>{
  let y=0;
  for(let i=0;i<=n;i++){
   let a=i===0?0:(x>>(i-1)&1), b=i===n?0:(x>>i&1);
   y|=(a^b)<<i;
  }
  return y;
 };
 const canonical=E(z)^1;
 for(let i=0;i<=n;i++){
  const x=z^((1<<i)-1);
  if((E(x)^canonical)!==(1<<i))throw Error("error index");
  checks++;
 }
 return formula(tape(z));
}
if(check(5,[2])!==2||check(14,[2,3,2,3])!==3)throw Error("instantiation");
return checks;
})();
const b=(()=>{
function newOrder(c,sz) {
 const h=Math.max(...sz),b=[];let j=c;
 for(const s of sz){b.push(j);j+=s;}
 const o=Array.from({length:c-h+1},(_,i)=>i);
 for(let r=0;r<h;r++){
  for(let i=0;i<sz.length;i++)if(r<sz[i])o.push(b[i]+r);
  if(r<h-1)o.push(c-h+1+r);
 }
 return o;
}
let count=0,seed=5135;
for(const [c,sz] of [[5,[2]],[14,[2,3,2,3]]]){
 const order=newOrder(c,sz), n=order.length;
 const f=x=>{
  if((x&((1<<c)-1))!==((1<<c)-1))return 0;
  let j=c;
  for(let s of sz){if(!(x&(((1<<s)-1)<<j)))return 0;j+=s;}
  return 1;
 };
 const A=[];
 for(let t=0;t<(n<10?1<<n:12000);t++){
  seed=(Math.imul(seed,1664525)+1013904223)>>>0;
  let z=n<10?t:seed&((1<<n)-1);
  if(n>10){let compulsory=0;for(let j=0;j<order.length;j++)if(order[j]<c&&j<t%(n+1))compulsory|=1<<order[j];z=(z&~((1<<c)-1))|(((1<<c)-1)^compulsory);}
  const v=[f(z)];for(let i of order)v.push(f(z^=1<<i));
  let r=v.reduce((s,a,i)=>s+(a!==v[(i+1)%v.length]),0);
  if(r>2)throw Error("separated alternatives");
  A.push(r);count++;
 }
 if(!A.includes(2))throw Error("no mixed transcript");
}
return count;
})();
if(a!==1053||b!==12128)throw Error("case count");
console.log(a+b);
```
