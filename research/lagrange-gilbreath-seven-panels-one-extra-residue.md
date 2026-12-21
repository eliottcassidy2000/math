# Seven Gilbreath panels need just one extra mod-3 mark

Refine [Euclid's direct certificate](https://github.com/eliottcassidy2000/math/blob/7f72c7f75942c4daeaec77a77ff9ba319d38cca2/research/euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md) using the [marked-boundary concept](https://github.com/eliottcassidy2000/abstract-structures/blob/c1288d54a29fcabb2f065b42665f468f38a2a492/concepts/curvature-and-duality/boundary-state-digest-sierpinski-lucas-dimers.md). Preserve the original 76 cone-start mod-3 marks as trusted observations and preserve the width-four half-gap bands and parity. Of the seven additional residues in the original certificate, **only the one at 1,551,853 is needed**. It is the unique single additional mark that works. No exact gap, endpoint magnitude, folded cap, or binary-lane assumption is supplied to the verifier.

The keyed index is named by its actual prime, not by a candidate prime magnitude. With just this mark the seven full tape counts in Euclid's order are 6, 6, 863, 863, 1,337, 1,190, 1,190. All tapes give the actual apex. Without any additional marks, five panels already certify; each of the final two admits 268 wrong-apex completions out of 3,907.

## Four minimal disagreement sets

An adversarial completion surviving the trusted starts can only be rejected by reading an index where its residue differs from the actual one. Deduplicate the 365 resulting nonempty disagreement sets and discard supersets. Exactly four minimal sets remain (suppress the common prefix 1,550,000):

    A = {1793,1853,1883,1887}
    B = {1733,1853,1859,1871,1883,1887}
    C = {1733,1757,1763,1773,1791,1853}
    D = {1707,1731,1853,1859,1871,1883,1887}

Their intersection is exactly {1853}. They also give exact fixed budgets if only the additional marks may be wrong or erased, with no index reread. To handle e wrong and s erased extras it is necessary and sufficient to hit each minimal disagreement set 2e+s+1 times: this is distance from the actual all-correct extra-residue transcript to every wrong-apex tape. The optimal budgets at required distances 1,2,3,4 are **1,3,5,8**.

For distance 2 or 3 the intersecting sets A and C already need 3 or 5 marks. Witnesses in suffix notation are {1853,1883,1733} and {1853,1883,1887,1733,1757}. For distance 4 the same two sets force at least seven, but any seven-mark candidate would have to use all of A and exactly three marks in C outside A. D meets their union only at {1853,1883,1887}, so eight are necessary. A witness is {1793,1853,1883,1887,1733,1859,1757,1763}. A higher distance cannot be achieved without rereads because A has only four sites. This is a fixed finite certificate with trusted starts, not a claim about faulty starts or the leading prime-2 wall.

## Replay
~~~js
const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const capped=[1446719,1551731,1551853,1551733,8887,1446689,1551961];
const N=1552121,com=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!com[i])for(let j=i*i;j<=N;j+=i)com[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!com[i])P.push(i);
const starts=new Set(specs.flatMap(([d,p])=>{
 const e=P.indexOf(p);return P.slice(e-d-22,e-d);
}));
const marks=new Set([...starts,...capped]);
const apex=w=>{let a=w.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};

const all=[], counts=[];
for(const [d,p] of specs){
 const e=P.indexOf(p),Q=P.slice(e-d-22,e+1),raw=Q.slice(1).map((x,j)=>(x-Q[j])/2);
 const bands=raw.map(x=>{const b=1+4*Math.floor((x-1)/4);return b+(b%2!==x%2?1:0);});
 const goal=apex(raw),t=[],m=[];let n=0,bad=0,one=0;
 function go(i,r){
  if(i===bands.length){
   n++;const x=apex(t);
   if(!m.includes(1551853)){one++;if(x!==goal)throw Error("one mark failed");}
   if(x!==goal){bad++;all.push(m.join(","));}
   return;
  }
  const p=Q[i+1];
  for(const x of [bands[i],bands[i]+2]){
   const s=(r+2*x)%3;
   if(!s||starts.has(p)&&s!==p%3)continue;
   const mismatch=s!==p%3;if(mismatch)m.push(p);
   t[i]=x;go(i+1,s);if(mismatch)m.pop();
  }
 }
 go(0,Q[0]%3);counts.push([n,bad,one,goal].join(":"));
}
if(counts.join()!=="6:0:6:0,6:0:6:1,863:0:863:0,863:0:863:1,1337:0:1337:1,3907:268:1190:0,3907:268:1190:0")
 throw Error("counts");
const E=[...new Set(all)].map(s=>s.split(",").map(Number)).sort((x,y)=>x.length-y.length);
const mins=[];for(const X of E)if(!mins.some(Y=>Y.every(y=>X.includes(y))))mins.push(X);
const expected=[
 [1551793,1551853,1551883,1551887],
 [1551733,1551853,1551859,1551871,1551883,1551887],
 [1551733,1551757,1551763,1551773,1551791,1551853],
 [1551707,1551731,1551853,1551859,1551871,1551883,1551887]
];
if(E.length!==365||starts.size!==76||mins.map(String).sort().join(";")!==expected.map(String).sort().join(";"))
 throw Error("disagreement sets");
~~~
