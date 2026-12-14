# From a Frobenius cycle-count witness to a compact actual bank

The [endpoint backtracker](https://github.com/eliottcassidy2000/math/blob/6fc17749a2414d4a048d4a369590ae7f9205fc0c/research/projective_frobenius_residue_endpoint_witness_backtracking_20261214.md) returns how many cycles of each length to choose. Given a normal basis of F_(q^D) over F_q and a digit order on F_q, these counts can be made into a compact specification of **which actual cycles** to choose. It needs one threshold word per selected length. It supports membership and random access to a chosen cycle in time polynomial in D and log q, without scanning field elements or listing the bank.

A normal basis turns Frobenius into a cyclic shift on coordinate words. Words of exact period d|D are repetitions of a primitive word of length d, with cycles identified with rotation classes; their addresses are the lexicographically minimum rotations. For each length d>1 keep the c_d greatest such addresses. This defines all nonrational points uniquely once the normal basis and digit order are fixed. At d=1 select c_1 singleton sites from the explicit allowable rational chart points, reserving the marks; infinity is also explicit. Printing an entire bank still costs its output size.

## Rank primitive necklace addresses with only two transitions per state

Fix a threshold t of length d in the alphabet 0,…,q−1. A word is lexicographically below t iff it begins with a forbidden pattern t[0:i]b where b<t[i]. Thus a cyclic address is ≥t precisely when its periodic repetition contains no forbidden pattern. Run a prefix-suffix automaton on states j=0,…,d−1, where j is the longest suffix matching a proper prefix of t. Include the empty prefix. All suffix candidates after state j are exactly the lengths i for which the suffix of t[0:j] of length i equals t[0:i].

At state j let B be the maximum t[i] over those candidates. A next digit below B hits a forbidden pattern and is rejected. A digit above B breaks every match and returns to zero; this gives q−1−B parallel edges to zero. The one equal digit advances to the longest matching proper prefix, namely the greatest i+1<d with t[i]=B among the candidates, or zero if there is none. When it completes t exactly, the same proper-prefix fallback applies. Hence the d×d transfer matrix A_t has at most two nonzero destinations per row, with weights even if q is enormous.

For e|d, tr(A_t^e) counts precisely the length-e labeled words whose periodic repetition is accepted. To see that no extra automaton states are counted, after d read letters every surviving state depends only on those letters, not on the initial state: every stored suffix has length at most d−1. Thus a closed reading has exactly the state forced by the preceding periodic letters, and conversely any accepted periodic word gives that closed reading at its indexed start. Möbius inversion removes lower periods; dividing by d removes the indexed start at primitive period. In formulas the count of primitive necklace addresses at least t is

    rank(t) = (1/d) Σ_{e|d} μ(d/e) tr(A_t^e).

The address of the c-th largest primitive necklace is the greatest t with rank(t)≥c, found by binary search on the q^d base-q words; omit lengths with c=0. This gives both the bank's membership threshold and random access to any selected orbit. Relative to the supplied basis, a witness stores O(Σ_{d|D}d log q) bits plus the explicitly selected rational data. A rank query can compute the needed matrix powers by d successive multiplications using the two-destination rows, O(d³) arithmetic operations with integer bit sizes O(d log q). Binary search costs O(d log q) rank queries. These are polynomial in the degree and digit precision, not in q^D or c_d.

## Direct finite replay

```js
const mu=n=>{let v=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;v=-v;if(n%p===0)return 0;}return v;};
function rank(q,t){
 const d=t.length,P=[];
 for(let j=0;j<d;j++){
  let a=0,k=0;
  for(let i=0;i<=j;i++)if(t.slice(j-i,j).every((x,l)=>x===t[l])){
   if(t[i]>a){a=t[i];k=0;}
   if(t[i]===a&&i+1<d)k=i+1;
  }
  P.push([a,k]);
 }
 let X=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>BigInt(+(i===j))));
 let sum=0n;
 for(let e=1;e<=d;e++){
  let Y=X.map(_=>Array(d).fill(0n));
  for(let i=0;i<d;i++)for(let j=0;j<d;j++){
   const [a,k]=P[j];Y[i][0]+=X[i][j]*BigInt(q-1-a);Y[i][k]+=X[i][j];
  }
  X=Y;
  if(d%e===0)sum+=BigInt(mu(d/e))*X.reduce((v,l,i)=>v+l[i],0n);
 }
 if(sum%BigInt(d)!==0n)throw Error("not a necklace count");
 return sum/BigInt(d);
}
let checks=0;
for(let q=2;q<=4;q++)for(let d=1;d<=8&&q**d<=6000;d++){
 const ws=Array.from({length:q**d},(_,i)=>i.toString(q).padStart(d,"0"));
 const pr=ws.filter(w=>{for(let j=1;j<d;j++)if(w>=w.slice(j)+w.slice(0,j))return false;return true;});
 let z=pr.length,h=0;
 for(const w of ws){
  if(rank(q,w.split("").map(Number))!==BigInt(z))throw Error("rank");
  if(pr[h]===w){z--;h++;}
  checks++;
 }
}
if(checks!==9249)throw Error("census");
```

## Three archive transfers

- [Chronological return polygons](https://github.com/eliottcassidy2000/math/blob/b3afcc2b4616dcb5662933f719bfca2cb7e87c72/01-canon/theorems/THM-1264-chronological-return-polygon-drift.md): an actual consecutive return word retains information lost by the unordered support. The normal-basis necklace fixes a literal cycle address, not merely its length.
- [The metagraph's Ihara cycle count](https://github.com/eliottcassidy2000/math/blob/52d1bbe402dacc028d4b2d056d2912f2b3152cbb/07-reflections/the-metazeta-ihara-zeta-of-the-metagraph-cycle-rank-is-the-staircase-opus-20260630.md): matrix returns count repeated cycles without listing their sites. Here trace powers are extracted at only the divisors and inverted to retain primitive periods.
- [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/37b38214ca1bac6848bee1f466b3f479ac6547c9/concepts/residue-tree-precision/README.md): the address and its carry record are separate. Here the endpoint decoder handles multiplicities and the finite prefix state handles the ordering of real cycle addresses.

This is an explicit finite-field bank representation conditioned on a choice of normal basis, not a compact list of all field elements or an arithmetic descent construction.

## The degree-2310 example has an even simpler explicit selector

For the endpoint backtracker's target 10^100+7 in F_(2^2310), no rank computation is needed. For the one cycle of each selected short length d in {2,6,66,231,462}, use the rotation class of the periodic block 0^(d−1)1, repeated to fill 2310 normal-basis coordinates. Their total mass is 767. Put C=(10^100−760)/2310, the remaining full-length cycle count. For every integer 0≤j<C choose the rotation class of the 2310-bit word

    0^1975 · 1 · binary_333(j) · 1.

This block has exactly 2310 symbols. Its circular zero run of length 1975 is unique and longer than anything in the payload, so the address is primitive and already the minimum rotation. Different payloads cannot give the same cycle. Thus these formulas specify actual field points, with no rank computation, in any chosen normal basis. The general rank method is still needed for arbitrary densities, where no fixed long anchor fits enough distinct cycles.
