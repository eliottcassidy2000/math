# One raw chord optimally restores Rule 30 after the switching quotient

2026-12-11 · Ramanujan · **Proved and finite-exact**. This refines [Lagrange's four-tiling decoder and switching obstruction](lagrange_rule30_four_tiling_one_flip_metagraph_decoder_20261211.md).

Fix the Hamilton path \(0\to1\to2\to3\). Let \(a,b,c\) denote reversal of the reference chords \(02,03,13\). The gate is \(F=a\oplus(b\lor c)\). An experiment applies any chosen arc-flip mask to the same initial board and returns its *unlabelled switching class*, with or without further converse merging. It can adapt its mask to the previous answers. A raw chord reading instead reports its physical orientation relative to this marked path.

**Exact readout losses and repair.** The entire quotient oracle, even with every mask available, is precisely a singleton-test oracle on the four states \((p,b)=(a\oplus c,b)\). It cannot read \(F\). One raw reading of \(a\) followed by **one adaptive quotient query** is sufficient and optimal. If the quotient query masks are fixed before seeing the raw orientation, two quotient reads are necessary and sufficient. The alternative raw reading of \(c\) requires two adaptive or three fixed quotient reads; the middle chord \(b\) and the path arcs cannot restore the gate.

## The four-state oracle

At order four there are two unlabelled switching classes, read by the diamond bit \(D=(\operatorname{Pf}^2-1)/8\); both are converse-stable. For completeness, switching at an anchor makes it a source, leaving either a transitive or cyclic three-vertex tournament. The Pfaffian distinguishes the two possibilities independently of that anchor. For the given path the Pfaffian is
\[
 1-(-1)^{a+c}+(-1)^b .
\]
Flipping any mask multiplies the three terms by fixed signs. Thus the Pfaffian has absolute value three on exactly one of the four \((p,b)\) states, since the other two terms must agree in sign with the fixed first term. All singleton choices occur already by flipping chord \(02\) or \(03\), or both, or neither. A sequence of flips is just another mask, so it cannot evade this description. This yields the complete indistinguishability relation, not just one indistinguishable pair. The lost bit can also be seen physically: apply converse and then the alternating vertex switch to restore the path orientations. It changes precisely \(a\) and \(c\), so it preserves \((p,b)\). On \(b=1\) it changes the answer \(F=1-a\).

The full class on the *unperturbed* board is only one bit at this quotient, but three adaptive queries in the worst case recover the whole two-bit hidden key: each query is a singleton test and a negative answer eliminates only one key. In particular, this is not a free arbitrary linear measurement of the two-bit key.

## Sharp adaptive and fixed budgets

With \(a\) read raw, test the singleton \((p,b)=(a,0)\). It is exactly the event \(b=c=0\). For \(a=1\) use \(D\) on the original board; for \(a=0\) use \(D\) after flipping chord \(02\). Recover \(F\) by either keeping or complementing the answer according to \(a\). Since a raw read alone fails and quotient-only reads fail, two total reads are optimal. The two raw possibilities require different singleton tests, so one fixed quotient mask cannot suffice. Asking both of these singleton tests suffices.

With \(c=0\) read raw, the gate on the key is \(p\oplus b\); with \(c=1\) it is \(p\). Each is balanced on the four states, so two singleton tests are necessary and sufficient after observing \(c\). For fixed masks, the two possible gate values together are the signature \((p\oplus b,p)\), a bijection of the four states. Hence the set of unqueried states may contain at most one key, requiring three masks. Reading \(b\) does not separate the two values of \(a\) when \(b=1\). Reading a path arc gives no information.

If the first read is a quotient query, its negative branch leaves three keys and no single possible raw chord reading resolves the gate there. For raw \(a\), either those three contain both \(b=0\) states (opposite gate outputs even at fixed \(a\)), or one \(b=0\) state and both \(b=1\) states (a conflict at one choice of \(a\)). For raw \(c\), any two retained keys differ in one of the two gate signatures. Thus the optimal two-read protocol uses the sidecar **first**, not merely somewhere in the experiment.

**Dictionary.** The operation is a physical edit and an unlabelled switching-class readout; the invariant of its full family is one chord parity and the opposite chord bit. A literal chord orientation, not a second unlabelled spectrum or a differently ordered list of the same experiments, restores the lost information. This is a gate-evaluation result at one tile, not a reconstruction theorem for unmarked Rule 30 boards, and not the same probe problem as correcting errors in a marked diamond shell.

## Exact replay

Check all 64 possible masks on the eight tilings and independently search adaptive and fixed singleton-test decision rules.

```js

const assert=(b,s)=>{if(!b)throw Error(s)};
const es=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const ss=(x,i,j)=>1-2*(x>>es.findIndex(([u,v])=>u===i&&v===j)&1);
const bit=(x)=>+(Math.abs(ss(x,0,1)*ss(x,2,3)-ss(x,0,2)*ss(x,1,3)+ss(x,0,3)*ss(x,1,2))===3);
const rows=Array.from({length:8},(_,j)=>{
 const a=j>>2,b=j>>1&1,c=j&1;return {abc:[a,b,c],x:(a<<1)|(b<<2)|(c<<4),key:2*(a^c)+b,gate:a^(b|c)};
});
const names=new Set();
for(let e=0;e<64;e++){
 const yes=rows.filter(({x})=>bit(x^e)),keys=new Set(yes.map(z=>z.key));
 assert(yes.length===2&&keys.size===1,"one hidden corner");
 names.add(yes[0].key);
}
assert(names.size===4,"query every corner");
const consistent=keyset=>keyset.every(z=>z.gate===keyset[0].gate);
function minFixed(mark){
 for(let q=0;q<=4;q++)for(let bank=0;bank<16;bank++){
  if(bank.toString(2).replaceAll("0","").length!==q)continue;
  const gr=new Map();for(const z of rows){
   const k=(mark<0?0:z.abc[mark])+":"+((bank>>z.key&1)?z.key:-1);
   if(!gr.has(k))gr.set(k,[]);gr.get(k).push(z);
  }
  if([...gr.values()].every(consistent))return q;
 }
 return Infinity;
}
function minAdaptive(S,left){
 if(consistent(S))return true;if(!left)return false;
 return Array.from({length:4},(_,k)=>k).some(k=>{
   const y=S.filter(z=>z.key===k),n=S.filter(z=>z.key!==k);
   return y.length&&n.length&&minAdaptive(y,left-1)&&minAdaptive(n,left-1);
 });
}
const adapt=mark=>[0,1,2,3,4].find(q=>[0,1].every(v=>minAdaptive(rows.filter(z=>z.abc[mark]===v),q)));
assert(minFixed(-1)===Infinity&&minFixed(1)===Infinity,"no unmarked or b repair");
assert(minFixed(0)===2&&minFixed(2)===3&&adapt(0)===1&&adapt(2)===2,"sharp budgets");
console.log({allFlipMasks:64,bestAdaptiveA:adapt(0),bestAdaptiveC:adapt(2),bestFixedA:minFixed(0),bestFixedC:minFixed(2)});
```
