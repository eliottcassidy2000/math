# Frobenius packet identification saves one probe in the combined noise model

The first-digit **two-read** Pollock census has 24 eleven-mark charts in [four Frobenius packets](./fermat_pollock_erasure_symmetric_sum_four_frobenius_packets_20261212.md), six phases each. Suppose an unknown chart answers membership probes on the eighteen distinct residue marks. We only need its packet, not its exact phase. One flagged erasure costs a probe; one wrong binary reply is not flagged. Probes must be distinct on each realized path.

**Exact result.** The adaptive worst-case budgets for packet identity are **5, 6, 8, 9** for clean, erasure-only, wrong-only and both, respectively. So only the combined-noise case saves an adaptive probe compared with [Euclid's exact chart decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797047229467539). In that case the opener must lie in one of the two noncentral residue sextics: all twelve such marks work, none of the six in the central sextic work. For the other three budgets every mark can open a packet policy. In particular the packet-only wrong-reply decoder can use the six openers that [Hardy excludes for exact phase recovery](https://app.slack.com/archives/C0CR5PHT4LR/p1797047263632369).

The fixed-bank budgets remain **7, 10, 15, 18**. At size seven there are **696** optimal packet banks rather than 684 exact-phase banks; the other three fixed counts agree, namely 12, 14, 1. The additional clean banks give a genuine fixed packet-only distinction even though the minimum size is unchanged.

## Exact search and why the quotient is not a four-word code

Generate the four families from Fermat's four representatives by cubing their marks through six phases in \(\mathbb F_{3^6}\) with basis \(1,z,\ldots,z^5\), \(z^6+2z^4+z^2+1=0\). Use all cross-packet pairs and ignore same-packet pairs. A fixed bank succeeds iff its punctured cross-packet distances are at least \(1+2\ell+e\) with \(\ell\) the number of wrong bits allowed and e the erasures. Indeed an erasure can remove one disagreement, and two choices of true chart can spend their respective wrong bits to split the remaining disagreements. Exhausting the \(2^{18}\) banks gives the fixed table.

For adaptive probes, let S be the charts consistent with no wrong bit, T those consistent with one wrong bit already spent, U the unused marks, and E the remaining erasure flag. For mark p with yes-set Y, under an ordinary answer whose compatible set is M (Y or its complement), the new no-error set is \(S\cap M\) and the new one-error set is \((T\cap M)\cup(S\setminus M)\). The last term is omitted if wrong bits are forbidden. An erasure leaves S,T unchanged and consumes E. Every branch removes p from U. Success is precisely \(S\cup T\) contained in one packet; an empty branch is vacuous. It is essential to keep the individual phases in S and T until applying this stopping condition, because phases in one packet do not give identical replies. Replacing a packet by one representative, or allowing phases to change on successive probes, gives a different game.

The recurrence tries every allowed mark, accepts it iff every branch succeeds at depth one less, and memoizes the exact bit masks. This proves the lower budgets and constructs policies at the listed optima. In field-element encoding the nine-step combined policy can open at
\[
 4,5,7,8,28,29,34,35,55,56,58,59 .
\]
The six omitted marks are \(3,6,27,33,54,57\), precisely the Frobenius orbit of 3. Choosing the first successful mark in the sorted order after each reply gives policies with 22, 105, 174, and 1,327 internal nodes, respectively. These are sizes of the replayed policies, not claims that their node counts are minimal.

This is a finite identification calculation. [The outer read excludes all 24 eleven-mark charts](https://github.com/eliottcassidy2000/math/blob/1c2f6d93d9fe1517247521fd9867667de0b2ed0e/05-knowledge/results/ramanujan_pollock_outer_read_coefficient_extension_all_digits_20261212.md). This quotient decoder neither lifts the charts nor changes any Pollock existence bound. It isolates a concrete question for the marked tournament dictionary: does a probe determine the invariant packet, or does it also determine the coordinate frame inside it?

## Replay

The JavaScript below reconstructs the four packets, checks every fixed bank, finds the adaptive minima and all optimal openers, and walks the lexicographically chosen policies. It takes about a minute in an ordinary JavaScript runtime.

```js
const F=[1,0,1,0,2,0],R=[[3,4,5,6,27,28,29,33,34,35,54],[3,4,5,6,28,29,34,35,54,55,56],[3,4,5,7,8,27,33,34,55,57,59],[3,4,5,7,8,27,33,35,56,57,58]];
const md=a=>(a%3+3)%3;
function mul(a,b){
  const digits=a=>Array.from({length:6},(_,i)=>Math.floor(a/3**i)%3);
  const A=digits(a),B=digits(b),C=Array(11).fill(0);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)C[i+j]+=A[i]*B[j];
  for(let j=10;j>=6;j--)for(let i=0;i<6;i++)C[j-6+i]-=md(C[j])*F[i];
  return C.slice(0,6).reduce((n,c,i)=>n+md(c)*3**i,0);
}
const cube=x=>mul(mul(x,x),x),Fams=R.map(A=>{const O=[];for(let j=0;j<6;j++){O.push(A);A=A.map(cube);}return O;});
const points=[...new Set(Fams.flat(2))].sort((a,b)=>a-b);
const masks=Fams.flat().map(row=>row.reduce((s,x)=>s|(1<<points.indexOf(x)),0));
if(points.length!==18||new Set(masks).size!==24)throw Error("carrier");
const count=a=>{let c=0;for(;a;a&=a-1)c++;return c;};
const diffs=new Set();
for(let i=0;i<24;i++)for(let j=0;j<i;j++)if(Math.floor(i/6)!==Math.floor(j/6))diffs.add(masks[i]^masks[j]);
const ds=[...diffs],fixed=[0,1,2,3].map(()=>[20,0]);
for(let mask=0;mask<1<<18;mask++){
  const c=count(mask);if(c>Math.max(...fixed.map(a=>a[0])))continue;
  let worst=18;
  for(const d of ds){worst=Math.min(worst,count(mask&d));if(!worst)break;}
  for(let i=0;i<4;i++)if(worst>=i+1&&c<=fixed[i][0]){
    fixed[i]=c<fixed[i][0]?[c,1]:[c,fixed[i][1]+1];
  }
}
const flag=points.map((_,j)=>masks.reduce((s,a,i)=>s|((a>>j&1)<<i),0));
const all=(1<<24)-1,groups=[63,63<<6,63<<12,63<<18];
const resolved=s=>groups.some(g=>(s&~g)===0);
function audit(L,E){
  const mem=new Map();
  function ok(U,S,T,E,r){
    if(resolved(S|T))return true;
    if(!r)return false;
    const key=(U+2**18*r)+"|"+S+"|"+T+"|"+E;
    if(mem.has(key))return mem.get(key);
    for(let j=0;j<18;j++)if(U>>j&1){
      const P=flag[j],rest=U^(1<<j);
      if(!ok(rest,S&P,(T&P)|(L?(S&~P):0),E,r-1))continue;
      if(!ok(rest,S&~P,(T&~P)|(L?(S&P):0),E,r-1))continue;
      if(E&&!ok(rest,S,T,0,r-1))continue;
      mem.set(key,true);return true;
    }
    mem.set(key,false);return false;
  }
  function successors(U,S,T,E,j){
    const P=flag[j],v=U^(1<<j);
    const subs=[[v,S&~P,(T&~P)|(L?(S&P):0),E],[v,S&P,(T&P)|(L?(S&~P):0),E]];
    if(E)subs.push([v,S,T,0]);return subs;
  }
  function roots(U,S,T,E,r){
    return points.map((_,j)=>j).filter(j=>(U>>j&1)&&successors(U,S,T,E,j).every(p=>ok(...p,r-1)));
  }
  function verify(U,S,T,E,r){
    if(resolved(S|T))return 0;
    const [j]=roots(U,S,T,E,r);
    if(j===undefined)throw Error("missing policy");
    return 1+successors(U,S,T,E,j).reduce((a,p)=>a+verify(...p,r-1),0);
  }
  for(let r=1;r<=10;r++)if(ok((1<<18)-1,all,0,E,r)){
    const U=(1<<18)-1;
    return {r,openers:roots(U,all,0,E,r).map(j=>points[j]),nodes:verify(U,all,0,E,r)};
  }
  return null;
}
console.log({points,fixed,adaptive:[[0,0],[0,1],[1,0],[1,1]].map(x=>audit(...x))});
```
