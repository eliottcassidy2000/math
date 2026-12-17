# Every optimal pair of fixed strict gap comparisons at width thirteen

A fixed bit reads the strict predicate `a_i<a_j` at the indicated one-based raw half-gap addresses; ties read false. For wheel-admissible width-13 tapes with both four-letter ends and the full four-gram record given, the optimal two-bit bank is **not unique**. There are exactly **ten** banks, up to the order of the two reads:

* Every bank contains `a5<a9` in that direction.
* The other bit is one of `a4<a8`, `a4<a9`, `a6<a8`, `a7<a10`, `a8<a9`, `a8<a12`, `a7<a5`, `a8<a5`, `a9<a8`, `a11<a8`.

The first bank is the [known sharp two-bit result](https://github.com/eliottcassidy2000/math/blob/27112dba58a6e9db1963f188851145819308ca96/research/gilbreath-fourgram-sharp-fixed-two-comparison-bits.md). The **orientation** matters: `a9<a5` is not an interchangeable substitute for `a5<a9`. This classification concerns raw strict comparison bits, not arbitrary measurements or actual consecutive-prime windows.

## Lower and upper certificates

Five explicit witness pairs, all admitting common wheel starts, suffice to rule out every other pair of strict tests (including arbitrary nonadjacent positions). Begin with all 12,090 distinct unordered banks from 156 oriented predicates. The witness list cuts the counts down to **309, 32, 17, 11, 10**. The candidates have now been reduced without any claim that the witness generator has enumerated all real tapes.

For the upper bound, use the 36 live equality/literal-prefix patterns from the cited [uncapped enumeration](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). Test each possible strict total order of its distinct labels. When both bits would agree, at most one free label occurs before the final position, and it is bounded above by a fixed label in **each of the ten banks**. Thus we can enumerate its actual value. The only potentially unbounded label is then a common tail:

* If the shorter prefixes differ in first failure, a finite tail interval is checked literally; for an unbounded interval, even independent wheel feasibility at each prime is enough to keep a candidate.
* If both prefixes are live, right-edge reflection gives the finite set of tails keeping either one live at the final row. If both already failed at the same depth, the tail is irrelevant.

The numbers of orders initially leaving both bits equal in the displayed bank order below are exact; none passes the height and wheel test. The proof allows separate wheel starts for the upper bound; the lower witnesses use common starts and so apply in that stronger restriction too.

## Replay

```js
const K=[[[0,1,2,3,4,5,5,5,4,5,5,4,2],[0,1,2,3,4,5,5,4,5,5,5,4,2],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,5,4,5,5,4,6],[0,1,2,3,4,5,5,4,5,5,5,4,6],[1,2,4,8,6,12,null],7],[[0,1,2,3,4,5,5,4,5,5,5,4,2],[0,1,2,3,4,5,5,5,4,5,5,4,2],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,4,5,5,5,4,6],[0,1,2,3,4,5,5,5,4,5,5,4,6],[1,2,4,8,6,12,null],7],[[0,1,2,3,4,3,5,4,3,4,3,4,5],[0,1,2,3,4,3,4,3,5,4,3,4,5],[1,2,4,8,10,12],6],[[0,1,2,3,4,3,5,4,3,4,3,4,6],[0,1,2,3,4,3,4,3,5,4,3,4,6],[1,2,4,8,10,12,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,1],[0,1,2,3,4,4,5,3,4,4,4,5,1],[1,2,4,8,6,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,3],[0,1,2,3,4,4,5,3,4,4,4,5,3],[1,2,4,8,6,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,6],[0,1,2,3,4,4,5,3,4,4,4,5,6],[1,2,4,8,6,null,null],6],[[0,1,2,3,4,4,5,3,4,4,4,5,1],[0,1,2,3,4,4,4,5,3,4,4,5,1],[1,2,4,8,6,10],6],[[0,1,2,3,4,4,5,3,4,4,4,5,6],[0,1,2,3,4,4,4,5,3,4,4,5,6],[1,2,4,8,6,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,1],[0,1,2,3,4,3,5,4,3,4,3,4,1],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,3],[0,1,2,3,4,3,5,4,3,4,3,4,3],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,5],[0,1,2,3,4,3,5,4,3,4,3,4,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,6],[0,1,2,3,4,3,5,4,3,4,3,4,6],[1,2,4,8,10,null,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,0],[0,1,2,3,4,3,5,3,4,3,4,3,0],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,2],[0,1,2,3,4,3,5,3,4,3,4,3,2],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,4],[0,1,2,3,4,3,5,3,4,3,4,3,4],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,5],[0,1,2,3,4,3,5,3,4,3,4,3,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,6],[0,1,2,3,4,3,5,3,4,3,4,3,6],[1,2,4,8,10,null,null],6],[[0,1,2,3,4,3,4,5,2,3,4,5,0],[0,1,2,3,4,5,2,3,4,3,4,5,0],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,2],[0,1,2,3,4,5,2,3,4,3,4,5,2],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,4],[0,1,2,3,4,5,2,3,4,3,4,5,4],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,6],[0,1,2,3,4,5,2,3,4,3,4,5,6],[1,2,4,8,10,null,null],5],[[0,1,2,3,4,1,2,3,5,4,1,2,3],[0,1,2,3,5,4,1,2,3,4,1,2,3],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,4,1,2,5],[0,1,2,3,5,4,1,2,3,4,1,2,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,4,1,2,6],[0,1,2,3,5,4,1,2,3,4,1,2,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,0],[0,1,2,3,5,1,2,3,4,1,2,3,0],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,4],[0,1,2,3,5,1,2,3,4,1,2,3,4],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,5],[0,1,2,3,5,1,2,3,4,1,2,3,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,6],[0,1,2,3,5,1,2,3,4,1,2,3,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,2,3,4,1],[0,1,2,3,5,2,3,4,1,2,3,4,1],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,2,3,4,6],[0,1,2,3,5,2,3,4,1,2,3,4,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,2],[0,1,2,3,5,3,4,1,2,3,4,1,2],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,5],[0,1,2,3,5,3,4,1,2,3,4,1,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,6],[0,1,2,3,5,3,4,1,2,3,4,1,6],[1,2,4,8,16,null,null],4]];
const W=[[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4],[[1,2,4,8,10,8,10,8,9,10,8,10,3],[1,2,4,8,10,8,9,10,8,10,8,10,3],8,6],[[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1],8,6],[[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1],7,5],[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12]];
const opts=[[[4,8],122],[[4,9],76],[[6,8],79],[[7,10],44],[[8,9],115],[[8,12],122],[[7,5],17],[[8,5],132],[[9,8],115],[[11,8],132]];
const ps=[3,5,7,11,13,17,19,23];
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];}
function ex(a){
 let tail=[];for(;a.length;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))tail.push(a.at(-1));
 let S=new Set([1]);for(let b of tail.reverse()){const T=new Set();for(let q of S){T.add(b+q);if(b>=q)T.add(b-q);}S=T;}return S;
}
function fail(a){let j=0;for(;a.length&&a[0]===1;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))j++;return j;}
function adm(A,B,p,joint){
 const all=(1<<p)-1, z=[A,B].map(w=>{let s=0,m=1;for(let x of w){s=(s+x)%p;m|=1<<s;}return m;});
 return joint?(z[0]|z[1])!==all:z.every(m=>m!==all);
}
const record=w=>JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join(",")).sort()]);
const bit=(w,i,j)=>w[i-1]<w[j-1];
const all=[];for(let i=1;i<=13;i++)for(let j=1;j<=13;j++)if(i!==j)all.push([i,j]);
let can=all.flatMap((x,i)=>all.slice(i+1).map(y=>[x,y]));
for(let h=0;h<W.length;h++){
 const [a,b,d,e]=W[h];
 if(record(a)!==record(b)||fail(a)!==d||fail(b)!==e||d===e||!ps.every(p=>adm(a,b,p,true)))throw Error("witness");
 can=can.filter(c=>c.some(([i,j])=>bit(a,i,j)!==bit(b,i,j)));
 if(can.length!==[309,32,17,11,10][h])throw Error("lower census");
}
const key=x=>x.map(t=>t.join()).sort().join("|");
if(can.map(key).sort().join(";")!==opts.map(([v])=>key([[5,9],v])).sort().join(";"))throw Error("candidate list");
for(const [other,expect] of opts){
 const bank=[[5,9],other];let count=0;
 for(const [a,b,V] of K)for(const o of perm(V.map((_,i)=>i))){
  const f=o.filter(i=>V[i]!=null).map(i=>V[i]);
  if(f.some((v,i)=>i&&v<f[i-1]))continue;
  const at=o.map((_,i)=>o.indexOf(i));
  const s=(w,i,j)=>at[w[i-1]]<at[w[j-1]];
  if(!bank.every(([i,j])=>s(a,i,j)===s(b,i,j)))continue;
  count++;
  const T=a.at(-1), tail=V[T]===null&&!a.slice(0,-1).includes(T);
  const mid=o.filter(i=>V[i]===null&&(!tail||i!==T));
  if(mid.length>1)throw Error("free labels");
  const c=V.slice(),i=mid[0], U=i===undefined?1:o.slice(at[i]+1).map(j=>V[j]).find(x=>x!==null);
  if(U===undefined)throw Error("unbounded middle");
  for(let w=i===undefined?0:1;w<U;w++){
   if(i!==undefined){if(V.includes(w))continue;c[i]=w;}
   const ord=()=>{const q=o.filter(j=>c[j]!==null).map(j=>c[j]);return q.every((x,k)=>!k||x>q[k-1]);};
   if(!ord()){if(i!==undefined)c[i]=null;continue;}
   const A=a.slice(0,-1).map(j=>c[j]), B=b.slice(0,-1).map(j=>c[j]);
   const x=fail(A),y=fail(B);
   function chk(t){
    const AA=[...A,t], BB=[...B,t];
    if(fail(AA)!==fail(BB)&&ps.every(p=>adm(AA,BB,p,false)))throw Error("upper counterexample");
   }
   if(!tail)chk(c[T]);
   else if(x!==y){
    const k=at[T],lo=k?c[o[k-1]]:0,hi=k<o.length-1?c[o[k+1]]:Infinity;
    if(hi===Infinity){
      if(ps.every(p=>Array.from({length:p},(_,t)=>t).some(t=>adm([...A,t],[...B,t],p,false))))throw Error("free tail");
    }else for(let t=lo+1;t<hi;t++)chk(t);
   }else if(x===12){
    for(const t of new Set([...ex(A),...ex(B)])){
     if(!t||c.includes(t))continue;c[T]=t;if(ord())chk(t);c[T]=null;
    }
   }
   if(i!==undefined)c[i]=null;
  }
 }
 if(count!==expect)throw Error("order census");
}
```

Archive cues: the [first-hit audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) gives the tail inversion, [Pell short reflection relations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) motivate retaining oriented predicates rather than an unsigned support, and [first-join versus first-drop frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md) keep the stopping event rather than reconstructing irrelevant order.
