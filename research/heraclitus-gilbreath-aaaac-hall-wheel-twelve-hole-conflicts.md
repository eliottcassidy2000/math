# Twelve-hole Gilbreath wheel conflicts on four A tapes and one C

Hold the exact tape multiset of [Erdős's eleven-hole construction](https://github.com/eliottcassidy2000/math/blob/5220e52902831549f8153660b4a1fdc357d44a36/research/erdos-gilbreath-aaaac-eleven-hole-conflict-absolute-bound.md) fixed. There are genuine **twelve-hole** minimal wheel conflicts at **127 and 131**. Each is sharp for its own seam: at each prime there is only one maximizing shift orbit, up to joint translation and permutation of the A blocks. In the canonical named blocks there are four maximizing hole choices at 127 and exactly one at 131. These are residue-board obstructions, not occurrences on consecutive primes. No claim is made here that 12 is the global maximum over every seam prime.

## Exact reformulation: one missing residue, one slot

Source-local enumeration gives the admissible singleton holes in A as {58,82,142,150,162,190,288}, with its only minimal local conflict the pair {142,288}; the C holes are {12,42,168,200,228,240} with no internal conflict. This means locally selectable hole sets are exactly the independent sets of a partition matroid: use one slot for the linked A pair and separate slots for all other holes. The replay recomputes these facts independently. Only primes at most the size of the local set need testing.

Fix a seam prime p and the five shifts. Mark every residue used by the shifted tapes. A sole-seam minimal conflict must fill each remaining residue *exactly once*: a redundant hole would still leave p saturated after deletion. Draw a bipartite graph from missing residues to named block slots, with an edge if that slot offers a hole giving that residue. There is a locally admissible seam conflict if and only if the graph has a matching covering the missing residues. Necessity follows from the private residue rule and from local admissibility under the sole-seam hypothesis (each block has fewer than all tested seam primes). Sufficiency for a physical integer lift is independent of the sizes of the starts: at each other relevant prime choose one absent class on each augmented block and translate them to a common missed class, then use CRT over these primes and the prescribed seam. Distinct positive lifts can be spaced by whole modulus periods. Deleting a hole reopens its private class at p, and all other primes were already safe. The displayed explicit lifts use only the prime prefix through 73 plus the seam, then check *all* primes that could saturate. This is the precise distinction between an internal partition-matroid constraint and a mixed wheel coverage obstruction.

## Exact seam census

| Prime | Maximum | Shift orbits | Hole choices per canonical orbit (sorted) |
|---:|---:|---:|---|
| 97 | 10 | 3 | 4, 4, 6 |
| 101 | 11 | 1 | 6 |
| 103 | 10 | 6 | 1, 2, 2, 3, 4, 4 |
| 107 | 11 | 1 | 2 |
| 109 | 11 | 2 | 1, 2 |
| 113 | 11 | 6 | 1, 1, 1, 1, 4, 8 |
| 127 | 12 | 1 | 4 |
| 131 | 12 | 1 | 1 |
| 137 | 10 | 1 | 2 |
| 139 | 9 | 1 | 1 |
| 149 | 2 | 1 | 1 |
| 151 | 9 | 1 | 2 |
| 157 | none | 0 | — |
| 163 | none | 0 | — |

At 127 one normalized shift vector is 0, 9, 30, 56, 32. At 131 it is 0, 2, 25, 98, 63. In each case four distinct anchor normals describe the same orbit; no tape-order restriction beyond the symmetry reduction is imposed.

## Standalone replay

For shifts, normalize an A to zero and sort the other three A shifts. At every tuple, first reject when the union of marks and all eligible singleton holes still misses a residue. For the remaining tuples use exact slot matching and canonicalize across all four anchor choices. Choice counts treat the five blocks as named in the canonical placement. All large lifts and masks are BigInt.

```js
const [AA,CC]=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294]];
const T=[AA,AA,AA,AA,CC];
function prime(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;}
const primes=Array.from({length:264},(_,i)=>i+2).filter(prime);
function admissible(U){return primes.every(p=>p>U.length||new Set(U.map(x=>x%p)).size<p);}
function local(a) {
 const H=Array.from({length:a.at(-1)-1},(_,i)=>i+1).filter(x=>!a.includes(x)&&admissible(a.concat(x))),bad=[];
 const M=1<<H.length;
 for(let s=1;s<M;s++){const b=H.filter((_,i)=>s>>i&1);if(!admissible(a.concat(b))&&b.every((_,i)=>admissible(a.concat(b.filter((_,j)=>i!==j)))))bad.push(b);}
 return [H,bad];
}
const [AH,AX]=local(AA),[CH,CX]=local(CC);
if(String(AH)!=="58,82,142,150,162,190,288"||String(AX)!=="142,288"||String(CH)!=="12,42,168,200,228,240"||CX.length)throw Error("local families");
const L=[AH,AH,AH,AH,CH].map(H=>({H}));function solve(p){
const F=(1n<<BigInt(p))-1n,E=Array.from({length:p},(_,j)=>1n<<BigInt(j));const P=T.map((A,b)=>E.map((_,s)=>{
  let m=0n,h=0n;for(const x of A)m|=E[(x+s)%p];for(const x of L[b].H)h|=E[(x+s)%p];return [m,m|h];
}));
const [A,,,,C]=P;
let best=null,bestN=-1,cnt=0, rows=new Map();
function check(sh,U){
 const h=[];for(let j=0;j<p;j++)if(U&E[j])h.push(j);
 if(h.length<bestN)return;
 const q=h.map(j=>L.flatMap(({H},b)=>H.flatMap((x,k)=>(x+sh[b])%p===j?[[b,x,(b<4&&(x===142||x===288))?8:k]]:[]))).sort((a,b)=>a.length-b.length);
 const H=[];function go(i,S){if(i===q.length)return true;for(const [b,x,k] of q[i]){const B=1n<<BigInt(9*b+k);if(S&B)continue;H.push([b,x]);if(go(i+1,S|B))return true;H.pop();}return false;}
 if(go(0,0n)){
  if(h.length>bestN){cnt=0;rows.clear();bestN=h.length;best={p,sh,H,classes:h};}
  cnt++;
  const key=sh.slice(0,4).map(a=>sh.slice(0,4).map(x=>(x+p-a)%p).sort((x,y)=>x-y).concat((sh[4]+p-a)%p).map(x=>String(x).padStart(3,"0")).join(",")).sort()[0];
  if(!rows.has(key)){
   const m=Array.from({length:q.length+1},()=>new Map());function count(i,S){if(i===q.length)return 1;const t=m[i];if(t.has(S))return t.get(S);let c=0;for(const [b,x,k] of q[i]){const B=1n<<BigInt(9*b+k);if(!(S&B))c+=count(i+1,S|B);}t.set(S,c);return c;}
   rows.set(key,count(0,0n));
  }
 }
}
for(let i=0;i<p;i++){const mi=A[0][0]|A[i][0],gi=A[0][1]|A[i][1];for(let j=i;j<p;j++){
 const mj=mi|A[j][0],gj=gi|A[j][1];for(let k=j;k<p;k++){
 const mk=mj|A[k][0],miss=F^(gj|A[k][1]);for(let l=0;l<p;l++){if(miss&~C[l][1])continue;check([0,i,j,k,l],F^(mk|C[l][0]));}
 }}}
return {p,best,bestN,cnt,orbits:rows.size,choices:[...rows.values()].sort((a,b)=>a-b)};
}

function lift(p,sh,H){
 const U=T.map((a,b)=>a.concat(H.filter(([i])=>i===b).map(([,x])=>x)));
 const P=Array.from({length:235+H.length-1},(_,i)=>i+2).filter(prime);
 let t=[0n,0n,0n,0n,0n],M=1n;
 for(const q of P.filter(q=>q<=73||q===p)){
  const miss=U.map(a=>Array.from({length:q},(_,i)=>i).find(j=>a.every(x=>x%q!==j)));
  const r=q===p?sh:miss.map(u=>(miss[0]-u+q)%q),z=BigInt(q),a=Number(M%z);
  let c=1;while(c*a%q!==1)c++;
  t=t.map((v,i)=>v+M*BigInt(((r[i]-Number(v%z)+q)*c)%q));M*=z;
 }
 t=t.map((x,i)=>x+2n*BigInt(i)*M);
 const mark=T.flatMap((a,i)=>a.map(x=>t[i]+BigInt(x))),hole=H.map(([i,x])=>t[i]+BigInt(x));
 if(new Set(mark.concat(hole)).size!==235+H.length)throw Error("physical overlap");
 const full=B=>P.filter(q=>new Set(B.map(x=>x%BigInt(q))).size===q).join();
 if(full(mark.concat(hole))!==String(p)||hole.some((_,i)=>full(mark.concat(hole.filter((_,j)=>j!==i)))))throw Error("CRT");
 return t.map(String);
}
const expected=[[97,10,3,[4,4,6]],[101,11,1,[6]],[103,10,6,[1,2,2,3,4,4]],[107,11,1,[2]],[109,11,2,[1,2]],[113,11,6,[1,1,1,1,4,8]],[127,12,1,[4]],[131,12,1,[1]],[137,10,1,[2]],[139,9,1,[1]],[149,2,1,[1]],[151,9,1,[2]],[157,-1,0,[]],[163,-1,0,[]]];
for(const row of expected){const z=solve(row[0]);if(JSON.stringify([z.p,z.bestN,z.orbits,z.choices])!==JSON.stringify(row))throw Error("seam census");}
for(const [p,s,H,t] of [[127,[0,9,30,56,32],[[4,228],[1,142],[0,288],[2,150],[0,190],[2,162],[4,168],[3,150],[3,58],[3,190],[1,162],[1,82]],["0","15097264432424350497761817246870","25609061877322413455136607275840","33021863746385735850549688147380","45953476165904680799031416122438"]],[131,[0,2,25,98,63],[[0,142],[1,150],[4,228],[0,162],[2,288],[0,58],[0,190],[4,12],[0,82],[3,150],[3,162],[3,190]],["0","13892360934635731961876359876980","23392283733865977324575333432280","32302176565496290877957198085420","44297006331232508270974635620668"]]])if(String(lift(p,s,H))!==String(t))throw Error("integer lift");
```
