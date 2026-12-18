# Unique minimum guard banks at four, five and seven hub returns

Start with the [depth-four through depth-six counts](https://github.com/eliottcassidy2000/math/blob/438af0617338fd58d1c93da163ea340a02c38bb2/research/gilbreath-hub-box-depth456-and-two-slot-obstruction.md), the [unique minimum at depth three](https://github.com/eliottcassidy2000/math/blob/827c587d5cfbb32fcce40c2c24ad8adea0583a95/research/gilbreath-hub-depth3-unique-minimal-seven-prime-bank.md), and the [seven-return triple](https://github.com/eliottcassidy2000/math/blob/263aa442af619ff244d3b7e8c4ca2bb1a3a6f49a/research/gilbreath-hub-seven-unique-triple-two-block-certificate.md). A sufficient bank is one that gives exactly the same physical word set as the full individually permissive bank selected at its depth. The following minimality and complete obstruction statements hold:

- **Four returns:** the **unique minimum** bank is {137,149,151,157,167,173,179,191,223,229}; it leaves 83,506 sequences.
- **Five returns:** the **unique minimum** bank is {137,139,149,179,191,193,199,223,229,233}; it leaves 164,224 sequences.
- **Six returns:** precisely two **inclusion-minimal** empty banks exist: **{199,223}** and **{139,193,199}**. The pair remains the unique minimum by cardinality, but 223 is not required in all sufficient banks. Prime 199 **is** required; removing it from the full bank leaves 83,925,216 sequences.
- **Seven returns:** the triple **{199,241,263}** is the unique inclusion-minimal bank. Every one of its three primes is required even if all other individually permissive primes are retained. Their private witness counts are respectively 1,458,747,648; 305,204,544; and 105,815,808.

This is compatible with [reentry at depths eight through ten](https://github.com/eliottcassidy2000/math/blob/b7268a506245af7d0c26b4ffc94a8a1e2b167987/research/gilbreath-hub-depth8-10-full-bank-reentry.md). Banks are reselected at each duration and do not form a fixed-wheel prefix tree. None of these results treats actual prime realizations.

## A reduced diagram at the five physical digits per return

Use the same [five-block offset lists](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Instead of representing the alphabet as 108 words at each step, keep each of their five named choices (alphabets 3,3,2,2,3). At prime p, each valid physical phase r imposes one product of allowed digits over all 5m slots, testing relative starts r+60060j. A state for a partially fixed word consists of the set of phase rows still possible. Fixing a digit intersects this with the named precomputed mask. If one remaining phase has every future digit free, return TRUE immediately; if none survives, return FALSE. This uses the actual common word before existentially discarding the phase label. All p>180m+1 are automatic.

Intern each nonterminal using (digit index, ordered child IDs). A node whose children all coincide becomes that child. In a common variable order this gives a canonical reduced diagram: equality of languages implies equality of IDs by induction on the earliest digit where their characteristic functions depend on the digit. Intersect two diagrams recursively at the first remaining variable, memoizing pairs of node IDs. Weight skipped levels by their alphabet product to count physical sequences, not the number of phases. The final diagrams through depths four and five were formed with only 635 and 804 nodes allocated before leave-one-out testing, respectively (including the diagrams for the separate primes).

For every prime p, intersect the prefix and suffix banks around p. Its diagram contains the full diagram. If the two differ, at their first unequal child there is an assignment accepted by the bank omitting p but not by the full bank. Recursing on such children gives a private witness without enumerating any complete word space. If the intersection of all necessary primes reproduces the full diagram, they are the unique inclusion-minimal and minimum banks. At depth six the 14 nontrivial prime diagrams allow exact enumeration of inclusion-minimal zero intersections; skip a prime if it leaves the current intersection unchanged, and accept an empty subset only if each member is necessary within it. Skipping is exhaustive: a prime redundant in a prefix remains redundant when intersecting with later primes.

Three archive transfers: the [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) groups interchangeable responses only after preserving their physical marks; the [guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) preserves the original order of the three allowed labels; and the [coherence-versus-cost card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) warns that individually viable phase rows need not have a viable shared choice.

## Replay

Regenerate blocks at the original hub from the five-block note, preserving order. This checks all private witnesses a second way, by inspecting actual endpoint residues. No assumption about hidden primes outside the finite automatic cutoff is needed.
```js
const hubDD=function hubDD(blocks,m,limit=3000000){
 const A=blocks.filter(B=>B.length>1),fixed=[...new Set(blocks.filter(B=>B.length===1).flat(2))];
 const D=Array.from({length:m},()=>A.map(B=>B.length)).flat(),K=D.length,S=60060,prod=Array(K+1).fill(1n);
 for(let j=K-1;j>=0;j--)prod[j]=BigInt(D[j])*prod[j+1];
 const nodes=[null,null], keys=new Map();
 function make(v,B){if(B.every(b=>b===B[0]))return B[0];const k=v+":"+B.join(",");if(keys.has(k))return keys.get(k);const q=nodes.length;if(q>=limit)throw Error("node limit");nodes.push([v,B]);keys.set(k,q);return q;}
 const c=new Map();function count(r,d=0){if(!r)return 0n;if(r===1)return prod[d];const [v,B]=nodes[r];if(!c.has(r))c.set(r,B.reduce((s,b)=>s+count(b,v+1),0n));return c.get(r)*prod[d]/prod[v];}
 function build(p){
  const bad=new Uint8Array(p);for(const o of fixed)bad[(p-o%p)%p]=1;
  const masks=A.map(B=>{const M=new Uint8Array(p).fill((1<<B.length)-1);for(let j=0;j<B.length;j++)for(const o of B[j])M[(p-o%p)%p]&=~(1<<j);return M;});
  const live=Array.from({length:p},(_,r)=>!bad[r]&&masks.every(M=>M[r]));
  const rows=[],seen=new Set();
  for(let r=0;r<p;r++){let ok=true,M=[];for(let j=0;j<m;j++){const t=(r+j*S)%p;if(!live[t]){ok=false;break;}for(const B of masks)M.push(B[t]);}if(ok){const z=M.join('');if(!seen.has(z)){seen.add(z);rows.push(M);}}}
  if(!rows.length)return 0;
  if(rows.some(R=>R.every((x,i)=>x===(1<<D[i])-1)))return 1;
  const mask=D.map(d=>Array(d).fill(0n));let bit=1n;
  for(const row of rows){for(let j=0;j<K;j++)for(let x=0;x<D[j];x++)if(row[j]>>x&1)mask[j][x]|=bit;bit<<=1n;}
  const mem=D.map(()=>new Map()),free=Array(K+1).fill(0n);
  let v=1n;for(const R of rows){free[K]|=v;for(let j=K-1;j>=0&&R[j]===(1<<D[j])-1;j--)free[j]|=v;v<<=1n;}
  function go(j,M){if(!M)return 0;if(j===K||M&free[j])return 1;if(mem[j].has(M))return mem[j].get(M);const r=make(j,mask[j].map(z=>go(j+1,M&z)));mem[j].set(M,r);return r;}
  return go(0,bit-1n);
 }
 const primes=[];for(let p=2;p<=180*m+1;p++)if(primes.every(q=>p%q))primes.push(p);
 const live=primes.filter(p=>p>=17).map(p=>[p,build(p)]).filter(([,q])=>q!==0);
 const active=live.filter(([,q])=>q!==1).map(([p,q])=>[p,q,count(q)]).sort((a,b)=>a[2]<b[2]?-1:a[2]>b[2]?1:a[0]-b[0]);
 const Nb=nodes.length,cache=new Map();
 function meet(a,b){
  if(!a||!b)return 0;if(a===1||a===b)return b;if(b===1)return a;if(a>b)[a,b]=[b,a];
  const k=a+":"+b;if(cache.has(k))return cache.get(k);
  const [v,A]=nodes[a],[w,B]=nodes[b],d=Math.min(v,w);
  const r=make(d,Array.from({length:D[d]},(_,i)=>meet(v===d?A[i]:a,w===d?B[i]:b)));cache.set(k,r);return r;
 }
 const pref=[1],suff=[1],steps=[];
 for(const [p,q] of active){const a=pref.at(-1),b=meet(a,q);pref.push(b);if(a!==b)steps.push([p,String(count(b))]);}
 const G=pref.at(-1),Na=nodes.length;for(let j=active.length-1;j>=0;j--)suff.push(meet(active[j][1],suff.at(-1)));
 function witness(a,b){
  if(a===b)return null;const d=[];
  for(let j=0;j<K;j++){let ok=false;for(let i=0;i<D[j];i++){const x=nodes[a]?.[0]===j?nodes[a][1][i]:a,y=nodes[b]?.[0]===j?nodes[b][1][i]:b;
   if(x!==y){d.push(i);a=x;b=y;ok=true;break;}}if(!ok)throw Error("canonical child mismatch");}
  if(a!==1||b!==0)throw Error("not a superset");return Array.from({length:m},(_,j)=>d.slice(5*j,5*j+5).reduce((n,v,k)=>n*D[5*j+k]+v,0));
 }
 const essentials=[];let E=1;
 for(let j=0;j<active.length;j++){const q=meet(pref[j],suff[active.length-1-j]);if(q!==G){essentials.push([active[j][0],String(count(q)-count(G)),witness(q,G)]);E=meet(E,active[j][1]);}}
 const minimallyEmpty=[];
 if(!G&&active.length<=17){
  function walk(i,H,J){for(let j=i;j<active.length;j++){
   const E=meet(H,active[j][1]);if(E===H)continue;const L=[...J,j];
   if(E)walk(j+1,E,L);
   else if(L.every(x=>L.reduce((z,y)=>x===y?z:meet(z,active[y][1]),1)!==0))minimallyEmpty.push(L.map(y=>active[y][0]).sort((a,b)=>a-b));
  }}
  walk(0,1,[]);
 }
 return {m,minimallyEmpty,live:live.length,active:active.length,words:String(count(G)),steps,Nb,Na,N: nodes.length,essentials,essentialSufficient:E===G,first:witness(G,0)};
};
const expected=[
 [4,"83506",[137,149,151,157,167,173,179,191,223,229]],
 [5,"164224",[137,139,149,179,191,193,199,223,229,233]],
 [6,"0",[199]],
 [7,"0",[199,241,263]]
];
let O=[[]];for(const B of blocks)O=O.flatMap(A=>B.map(Q=>[...A,...Q]));
O=O.map(w=>[...new Set(w)]);
const primes=[];for(let p=2;p<=1261;p++)if(primes.every(q=>p%q))primes.push(p);
for(const [m,count,ess] of expected){
 const a=hubDD(blocks,m);
 if(a.words!==count||a.essentials.map(v=>v[0]).sort((x,y)=>x-y).join()!==ess.join())throw Error("bank "+m);
 if(a.essentialSufficient!==(m!==6))throw Error("sufficiency "+m);
 if(m===6&&JSON.stringify(a.minimallyEmpty.sort())!=="[[139,193,199],[199,223]]")throw Error("depth-six antichain");
 const live=primes.filter(p=>p>=17&&p<=180*m+1).filter(p=>{
  const ok=new Uint8Array(p);
  for(const w of O){const bad=new Uint8Array(p);for(const o of w)bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])ok[r]=1;}
  return ok.some((v,r)=>v&&Array.from({length:m},(_,j)=>ok[(r+60060*j)%p]).every(Boolean));
 });
 for(const [p,n,w] of a.essentials){
  const offsets=w.flatMap((k,j)=>O[k].map(o=>o+60060*j));
  const veto=live.filter(q=>new Set(offsets.map(o=>o%q)).size===q);
  if(veto.join()!==String(p))throw Error("private witness "+m+","+p);
 }
}
```
