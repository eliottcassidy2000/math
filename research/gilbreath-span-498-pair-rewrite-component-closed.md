# Two-at-a-time rewrites do not enlarge the span-498 one-hole component

[Hardy's direct-jump bound](https://github.com/eliottcassidy2000/math/blob/2e4e0487546efb2d2ae9aa72456721cc604f3768/research/gilbreath-span-498-ceiling-149-minimum-direct-jump-to-302.md) excluded a direct two-coordinate jump from the original component to actual hole 302 but left open a chain through other components. On the same ceiling-149 instance, **chains of two-at-a-time rewrites cannot leave the 1,160-state component**, not merely that they cannot go directly to 302. Thus the minimum simultaneous rewrite budget for reaching 302 while maintaining one hole is exactly three, using Hardy's three-coordinate move for the upper bound.

The enlarged component has 2,561 undirected edges that change one residue and 13,439 that change exactly two. Among the latter, 4,403 cannot be split into two legal one-coordinate rewrites in either order, even though their endpoints stay in the original one-rewrite component. This separates a local obstruction to batching from actual reachability.

## Exact pair-neighbor test

Fix a current optimum, two distinct guards i and j, and all the other residues. Let R be the skipped sites not covered by those other residues, including the current hole. For a safe new residue b at i, let L be the sites in R it does not hit. A new residue at j must cover all but one of L. If L has at least two sites, a candidate residue at j must include at least one of the first two such sites, so only those two residues need testing. If L has one site, test all safe residues at j that avoid it. The replay also verifies that L is never empty for any processed choice; an empty L with a valid second residue would give a full cover, already excluded by the ceiling-149 certificate.

To avoid scanning all residues at i, first test those hitting R. If none of the new residue's sites lie in R, it is interchangeable with every other such choice for the coverage test, so enumerate that bucket only if j can cover all but one of R on its own. Distinct residue classes that hit R leave distinct residual masks because the classes partition the sites. Counting directed edges gives twice the undirected counts. For a two-coordinate edge, we explicitly test both intermediate assignments to determine whether it is locally serializable. Breadth-first search stops only when the queue is exhausted. Actual offsets are twice the half-offsets printed below. This is a reconfiguration result about finite modular covers, not an all-prime packet or a consecutive-prime theorem.

```js
const R=[[3,2],[5,2],[7,6],[11,4],[13,3],[17,12],[19,12],[23,6],[29,22],[31,11],[37,19],[41,33],[43,21],[47,10],[53,25],[59,49],[61,30],[67,28],[71,1],[73,32],[79,45],[83,2],[89,79],[97,26],[101,53],[103,60],[107,58],[109,99],[113,43],[127,48],[131,100],[137,106],[139,66],[149,61],[151,40]];
const O=[0,9,18,24,36,39,54,84,96,129,141,171,186,189,201,219,234,249];

function component(R,O){
 R=R.slice(0,-1);
 const U=Array.from({length:250},(_,i)=>i).filter(x=>!O.includes(x)), F=(1n<<BigInt(U.length))-1n;
 const bits=U.map((x,i)=>1n<<BigInt(i)), idx=new Map(bits.map((b,i)=>[b,U[i]]));
 const M=R.map(([p])=>Array.from({length:p},(_,a)=>O.some(x=>x%p===a)?null:U.reduce((m,x,i)=>m|(x%p===a?bits[i]:0n),0n)));
 const safe=M.map(m=>m.flatMap((x,i)=>x===null?[]:[i]));
 const key=a=>String.fromCharCode(...a);
 let pairArcs=0,hardPairArcs=0,oneArcs=0;let start=key(R.map(([,a])=>a));const q=[start], ds=new Map([[start,[-1,0,null]]]), holes=new Map();
 const add=(s,i,b,j,c,h)=>{const a=s.split("");a[i]=String.fromCharCode(b);if(j>=0)a[j]=String.fromCharCode(c);const t=a.join("");if(ds.has(t))return;const depth=ds.get(s)[1]+1;ds.set(t,[s,depth,j<0?[[R[i][0],b]]:[[R[i][0],b],[R[j][0],c]]]);q.push(t);if(!holes.has(h))holes.set(h,t);};
 const lo=m=>m&(-m);
 const one=m=>m!==0n&&(m&(m-1n))===0n;
 for(let a0=0;a0<q.length;a0++){
  const s=q[a0],a=Array.from(s,c=>c.charCodeAt(0)),V=a.map((x,i)=>M[i][x]),P=[0n],S=Array(V.length+1).fill(0n);
  for(let i=0;i<V.length;i++)P.push(P[i]|V[i]);for(let i=V.length-1;i>=0;i--)S[i]=S[i+1]|V[i];
  const H=F^P.at(-1),x=idx.get(H);if(x===undefined)throw Error("input optimum");
  if(!holes.has(x))holes.set(x,s);
  for(let i=0;i<V.length;i++){
   const priv=F^(P[i]|S[i+1]),p=R[i][0];
   for(const b of safe[i]){
    if(b===a[i])continue;const h=idx.get(priv&~M[i][b]);if(h!==undefined){oneArcs++;add(s,i,b,-1,-1,h);}
   }
   let mid=0n;
   for(let j=i+1;j<V.length;j++){
    const rest=F^(P[i]|mid|S[j+1]);mid|=V[j];
    const pp=R[j][0];
    const groups=new Map(), covered=new Set();
    for(let z=rest;z;z^=lo(z)){const b=idx.get(lo(z))%p;if(b!==a[i]&&M[i][b]!==null)covered.add(b);}
    for(const b of covered)groups.set(rest&~M[i][b],[b]);
    // When i hits no residual site, j must cover all but one itself; avoid even scanning unused
    // i-residues until that cardinality/congruence test passes.
    const q0=rest^lo(rest), rc=idx.get(lo(rest))%pp;
    const rc2=q0?idx.get(lo(q0))%pp:rc;
    const onlyJ=[rc,rc2].some(c=>c!==a[j]&&M[j][c]!==null&&one(rest&~M[j][c]));
    if(onlyJ)groups.set(rest,safe[i].filter(b=>b!==a[i]&&!covered.has(b)));
    for(const [left,bs] of groups){
     if(!left)throw Error("zero residual needs checking");
     const l=lo(left), ll=lo(left^l);const c=idx.get(l)%pp;
     const test=c=>{if(c===a[j]||M[j][c]===null)return;const h=idx.get(left&~M[j][c]);if(h!==undefined)for(const b of bs){pairArcs++;const hi=F^(P[i]|S[i+1]|M[i][b]),hj=F^(P[j]|S[j+1]|M[j][c]);if(!one(hi)&&!one(hj))hardPairArcs++;add(s,i,b,j,c,h);}};
     if(!ll){for(const cc of safe[j])test(cc);}
     else {test(c);const d=idx.get(ll)%pp;if(d!==c)test(d);}
    }
   }
  }
 }
 return {oneArcs,pairArcs,hardPairArcs,discovered:q.length,holes:[...holes.keys()].sort((a,b)=>a-b)};
}

const got=component(R,O);
if(JSON.stringify(got)!==JSON.stringify({"oneArcs":5122,"pairArcs":26878,"hardPairArcs":8806,"discovered":1160,"holes":[40,43,58,79,85,106,154,175,220]}))throw Error(JSON.stringify(got));
```
