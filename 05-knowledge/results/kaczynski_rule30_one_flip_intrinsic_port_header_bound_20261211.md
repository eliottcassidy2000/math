# Seven ports cannot carry a fully one-flip-corrected named Rule 30 header

2026-12-11. The [compact Rule 30 header tower](hadamard_rule30_port_profile_header_and_hamming_tower_20261211.md) protects later payload arcs and expressly does not protect the header. Here is the exact obstruction to adding header protection alone, even if an oracle already supplies the correct port vertex set. Require recovery of the entire clean *named* port tournament, including the names subsequently used by the payload decoder, after at most one flip of a port-to-port arc. With a header that consists solely of the induced port tournament:
- on 4, 5 or 6 vertices no rigid header achieves this, even for one fixed message;
- on 7 vertices exactly 65 isomorphism classes are individually eligible, and **at most seven different messages** can be supported together;
- seven is attained without any nesting constraint by canonical arc masks \(42,291,548,632,818,1077,4722\).

Thus a seven-port header cannot correct arbitrary internal flips and recover the 16 startup histories by this mechanism. Extra contacts, a collective decoder with later rows, or larger ports could change the bound. This does not restrict the existing payload-error-only result.

## Distance criterion

Write the arc mask on fixed physical vertices, but allow all relabelings of each chosen clean header. To recover the clean naming, any two labeled masks arising from a selected family (including two relabelings of the *same* type) must have Hamming distance at least 3. Also aut must be trivial: nontrivial automorphisms give two names for the same mask before corruption. This is necessary because radius-one balls intersect exactly at distances up to two. It is sufficient by nearest recovery, since the possible masks are finite. Every orbit member has the same self-distance to the nearest distinct orbit member, because relabeling is an isometry on the arc cube (it permutes and possibly complements coordinates).

For distinct types whose self-distance already passes, it suffices to compare the two lists of isomorphism classes of radius-one neighbors of their canonical masks. If two neighbors have the same class, relabel one comparison to place both neighbors on the same observed mask. Conversely every collision under a placement appears in those canonical lists. This converts the exact capacity to a maximum clique on the eligible types, with edges for disjoint neighbor-class lists.

The exhaustive count processes one mask per orbit using the full permutation action, not a sample of tournament representatives. The 7-vertex compatibility graph has 65 vertices and 934 edges. The clique recursion below uses only the upper bound that a partial clique cannot be extended by more than its pending pool size, and certifies maximum exactly seven.

## Replay

```js
const memo=new Map;
function perms(n){if(!memo.has(n)){function p(A){if(!A.length)return[[]];return A.flatMap((a,i)=>p(A.filter(x=>x!==a)).map(P=>[a,...P]))}memo.set(n,p(Array.from({length:n},(_,i)=>i)))}return memo.get(n)}
function adj(n,x){let A=Array(n).fill(0),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(x>>k&1)A[i]|=1<<j;else A[j]|=1<<i;return A}
function code(A,P){let z=0,k=0;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++,k++)z|=((A[P[i]]>>P[j])&1)<<k;return z}
function canon(A){let z=Infinity,c=0,perm;for(let P of perms(A.length)){let f=code(A,P);if(f<z){z=f;c=1;perm=P}else if(f===z)c++}return [z,c,perm]}
function prime(A){let n=A.length,U=(1<<n)-1;for(let S=1;S<U;S++){if(!(S&(S-1)))continue;let mod=true;for(let i=0;i<n;i++)if(!(S>>i&1)&&(A[i]&S)!==S&&(A[i]&S)!==0){mod=false;break}if(mod)return false;}return true}
function ext(A,mask){let n=A.length;return [...A.map((x,i)=>x+((mask>>i&1)<<n)),((1<<n)-1)^mask]}

function robust(n){
const limit=1<<(n*(n-1)/2), table=new Int32Array(limit).fill(-1),C=[],r=[];
for(let z=0;z<limit;z++)if(table[z]<0){let A=adj(n,z), seen=new Set(perms(n).map(P=>code(A,P)));let d=Infinity;for(let y of seen){table[y]=z;if(y!==z){let x=y^z,k=0;while(x){x&=x-1;k++;}d=Math.min(k,d===Infinity?k:d);}}C.push(z);let has0=seen.size!==perms(n).length;if(!has0&&d>=3)r.push(z);}
let balls=new Map(r.map(z=>[z,new Set([z,...Array.from({length:n*(n-1)/2},(_,j)=>table[z^(1<<j)])])]));
let pairs=[];for(let a of r)for(let b of r)if(a<b&&[...balls.get(a)].every(x=>!balls.get(b).has(x)))pairs.push([a,b]);return {n,classes:C.length,robust:r,pairs};}
for(const [n,cl,eligible] of [[4,4,0],[5,12,0],[6,56,0],[7,456,65]]){
  const a=robust(n);
  if(a.classes!==cl||a.robust.length!==eligible)throw Error("orbit census");
  if(n!==7)continue;
  if(a.pairs.length!==934)throw Error("compatibility");
  const I=new Map(a.robust.map((x,i)=>[x,i])),E=a.robust.map(()=>0n);
  for(let [x,y] of a.pairs){
    let i=I.get(x),j=I.get(y);
    E[i]|=1n<<BigInt(j);E[j]|=1n<<BigInt(i);
  }
  let best=[];
  function scan(S,P){
    while(P){
      if(S.length+P.toString(2).replaceAll("0","").length<=best.length)return;
      const b=P&-P,i=b.toString(2).length-1;P^=b;
      scan([...S,i],P&E[i]);
    }
    if(S.length>best.length)best=S;
  }
  scan([], (1n<<BigInt(E.length))-1n);
  if(best.length!==7)throw Error("clique");
  console.log(best.map(i=>a.robust[i]));
}

```
