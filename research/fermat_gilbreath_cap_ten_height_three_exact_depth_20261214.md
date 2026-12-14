# Physical gap cap ten: exact height-three cutoff in the prime-wheel model

Use normalized gaps g/2−1 and let depth count the absolute-difference steps from those gaps. **For consecutive odd primes and physical gaps at most 10, every cell at depth 31 or later has normalized height at most two.** The cutoff for height three is sharp for locally admissible gap words: depth 30 has exactly one witness up to reversal, given below. We do not claim a real prime occurrence at depth 30, that all later cells are binary, or progress at the prime-3 wall of the unbounded array.

This fills the cap-10 gap left by the [one-below-ceiling transfer for caps 2 mod 6](https://github.com/eliottcassidy2000/math/commit/072f59570185940931377a8076d558601f22a0f2). It uses the [exact-ceiling endpoint lemma](https://github.com/eliottcassidy2000/math/commit/cd3c7a0836dfc988f94762368db38f2c42b1f6bc) one row lower than usual, followed by a finite marked-word calculation, not by transferring the higher-cap color rule to a different residue class.

## Carry the row-two extreme bit and the top residue address together

Write the half-gaps as a sequence in {1,2,3,4,5}. At row two, height four would require just the two extreme half-gaps 1 and 5 by the endpoint lemma. For a window of primes above 3 these nonzero opposite steps must alternate modulo 3, and their first differences are constant, which forbids height four at row two. Thus row two has cap three. If a depth-d apex is three, its full ancestor row at depth two is in {0,3}. In that row the next differences act by XOR on the bit marking 3. This is an exact restriction: the extremal row-two condition *and* the odd Pascal-weighted sum give height three.

Use first the prime wheel P={3,5,7,11}, M=1155. For each missing residue independently translate it to zero, then use CRT to combine the translates. Every admissible offset word is thus represented as a walk of nonzero residues at all four primes. A state (s,a,b) gives the residue before two consecutive half-gaps a,b; all of s,s+a,s+a+b must avoid zero at each prime. Appending c leads to (s+a,b,c) and emits | |a−b|−|b−c| |, which must be zero or three. A path of m edges describes m+2 half-gaps and depth d=m+1. Only paths that use an edge emitting three can qualify. Reverse reachability before such an edge and forward reachability after it are acyclic (the full graph has cycles, which is why the emitting edge must stay marked). The maximum marked path has 39 edges, giving d≤40 before the remaining prime tests.

Enumerate every such path from length 39 down, cutting off prefixes and suffixes by the exact longest lengths. For a path of m edges, edge i is active iff i and m−1−i have disjoint binary 1-bits. After requiring odd parity and sieving each full offset set at the remaining primes ≤d+2, the first nonempty depth is 30. The two oriented witnesses are reverses. One half-gap word is
```
3 4 5 4 5 4 3 2 1 2 3 4 5 1 5 1 5 4 5 1 5 1 5 4 5 4 5 4 5 1 2
```
No old prime larger than 41 is needed to veto any depth above 30. For actual prime windows starting at an odd prime ≤41, the first 32 consecutive primes from that starting point already include a gap of 14 (direct trial division), so no cap-10 window of depth at least 31 is missed by treating residues as nonzero. At starting primes >41 the upper bound is unconditional. Dickson's conjecture would turn the admissible witness into a consecutive-prime window by guarding all unselected offsets with fresh primes. No such assertion is made unconditionally.

## Replay

```js
function run(P){const st=[],by=new Map();let ms=1;for(const p of P)ms*=p;const valid=(x)=>P.every(p=>x%p!==0);for(let s=0;s<ms;s++)if(valid(s))for(let a=1;a<=5;a++)if(valid(s+a))for(let b=1;b<=5;b++)if(valid(s+a+b)){by.set([s,a,b].join(),st.length);st.push([s,a,b]);}const adj=st.map(()=>[]),rev=st.map(()=>[]),hot=[];for(let i=0;i<st.length;i++){const [s,a,b]=st[i];for(let c=1;c<=5;c++){const j=by.get([(s+a)%ms,b,c].join());if(j===undefined)continue;const d=Math.abs(Math.abs(a-b)-Math.abs(b-c));if(d!==0&&d!==3)continue;adj[i].push(j);rev[j].push(i);if(d===3)hot.push([i,j]);}}const reach=(seed,G)=>{let q=[...new Set(seed)],has=new Set(q);for(let z=0;z<q.length;z++)for(const j of G[q[z]])if(!has.has(j)){q.push(j);has.add(j);}return has};const left=reach(hot.map(x=>x[0]),rev),right=reach(hot.map(x=>x[1]),adj);function topo(set,G){let d=new Map([...set].map(i=>[i,0]));for(const i of set)for(const j of G[i])if(set.has(j))d.set(j,d.get(j)+1);let q=[...set].filter(i=>!d.get(i)),dp=new Int32Array(st.length);for(let k=0;k<q.length;k++){const i=q[k];for(const j of G[i])if(set.has(j)){dp[j]=Math.max(dp[j],dp[i]+1);d.set(j,d.get(j)-1);if(!d.get(j))q.push(j);}}return [q.length!==set.size,dp]}const [cl,dl]=topo(left,adj),[cr,dr]=topo(right,rev);const best=cl||cr?null:Math.max(...hot.map(([i,j])=>dl[i]+1+dr[j]));return{P,st,adj,rev,hot,ms,dl,dr,best,cl,cr}}
const g=run([3,5,7,11]);if(g.cl||g.cr||g.best!==39)throw Error("marked wheel");
const other=[13,17,19,23,29,31,37,41];
const isHot=(i,j)=>Math.abs(Math.abs(g.st[i][1]-g.st[i][2])-Math.abs(g.st[i][2]-g.st[j][2]))===3;
const L=new Int16Array(g.st.length).fill(-1), R=new Int16Array(g.st.length).fill(-1);
function len(i,G,D){if(D[i]>=0)return D[i];let v=0;for(const j of G[i])v=Math.max(v,1+len(j,G,D));return D[i]=v;}
const back=i=>len(i,g.rev,L), ahead=i=>len(i,g.adj,R);
const counts=[];
for(let m=g.best;m>=29;m--){
 let paths=0; const found=new Set();
 function test(t){paths++;let par=0;for(let i=0;i<m;i++)if((i&(m-1-i))===0&&isHot(t[i],t[i+1]))par^=1;
  if(!par)return;const w=[g.st[t[0]][1],g.st[t[0]][2],...t.slice(1).map(j=>g.st[j][2])];
  const span=[0];for(const a of w)span.push(span.at(-1)+a);
  if(other.some(p=>p<=span.length&&new Set(span.map(a=>a%p)).size===p))return;found.add(w.join(","));
 }
 function suffix(i,t,k){if(!k){test(t);return;}for(const j of g.adj[i])if(ahead(j)>=k-1){t.push(j);suffix(j,t,k-1);t.pop();}}
 function prefix(i,t,k){if(!k){suffix(t[0],t.slice().reverse(),m+1-t.length);return;}
  for(const j of g.rev[i])if(back(j)>=k-1){t.push(j);prefix(j,t,k-1);t.pop();}
 }
 for(const [u,v] of g.hot)for(let k=0;k<m;k++)if(back(u)>=k&&ahead(v)>=m-1-k)prefix(u,[v,u],k);
 if(found.size!==(m===29?2:0))throw Error([m,[...found]]);
 counts.push([m+1,paths,[...found]]);
}
const small=Array.from({length:230},(_,i)=>i+3).filter(x=>Array.from({length:Math.floor(Math.sqrt(x))-1},(_,j)=>j+2).every(p=>x%p));
for(let i=0;small[i]<=41;i++)if(!small.slice(i+1,i+32).some((q,j)=>q-small[i+j]>10))throw Error("small exception");
console.log(counts);
```

## The two extra primes are necessary relative to the base wheel

For the height cutoff (as distinct from enumerating all sharp words at depth 30), keep only 13 and 17 beyond the base P={3,5,7,11}. In the replay replace the definition of other by [13,17] and test depths 31 through 40 only. It still finds no witness. Among the parity-surviving base-wheel paths in those depths, 2,786 marked presentations have exactly one prime veto, 13, and 190 have exactly one prime veto, 17, in the complete wheel. Thus neither 13 nor 17 can be replaced by any combination of the other additional primes while holding the base fixed. Counts here are presentations with a marked emitting edge and initial residue, not counts of distinct gap words.
