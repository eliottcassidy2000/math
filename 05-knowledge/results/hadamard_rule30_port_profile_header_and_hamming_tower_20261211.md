# Use the Rule 30 port profile itself as the first rows' header

[Hardy's rigid single-guard tower](https://github.com/eliottcassidy2000/math/blob/f02c079710920c89cf397879b65db3bc851431a5/05-knowledge/results/hardy_rule30_one_vertex_row_single_guard_tower_20261211.md) keeps the row and port roles recognizable with a rigid four-vertex guard. Rather than give every row a vertex, use the **induced shape of the ports** to store the initial history. This gives a rigid tower of order **\(t+8\)** without noise, and a rigid tower of order **\(t+10\)** correcting one payload-arc flip per row. In the second tower the first vertex addition completes the port header; every later addition is one data-row vertex. Neither result claims to correct structural or header edits.

## A rigid order-\(t+8\) codec

Let \(G\) be the four-vertex order with just the last-to-first arc reversed. It is rigid, strong, and has no proper nontrivial strong module. On the four ports \(P\), use the transitive tournament for initial center bit 0, and a second copy of \(G\) for bit 1. Put \(G\to P\), and every later row vertex dominates \(G\). The row vertices from times \(1,\ldots,t\) remain transitive and chronologically ordered. Use the contacts from each row to the intrinsically ordered ports for its payload (three bits at \(t=1\), four new outer bits thereafter). The static port profile is unchanged. This is an alternative to [Nemenyi's independently obtained rigid order (t+8) construction](https://github.com/eliottcassidy2000/math/blob/9279b0318fc6539977be292ed74a2c7f9c59b281/05-knowledge/results/rule30_causal_tournament_t_plus_eight_feedback_ports_20261211.md).

The guard is the only inclusion-minimal nontrivial strong module with four dominated vertices and a transitive dominating side. The reason is the module argument: a nontrivial strong module cannot overlap \(G\) properly, and one disjoint from \(G\) cannot mix rows and ports since \(G\) sees them oppositely. The row side has no nontrivial strong subtournament. So the only possible competing minimal strong module is all of \(P\) in the bit-one case. Its dominating set contains \(G\) and is therefore not transitive, ruling it out. The transitive or rigid reversed-end order of \(P\) now reconstructs bit 0, all four port names, and hence the row payloads. Both ordered roles and the rigid guard are fixed pointwise by every automorphism.

A direct replay of this decoder checks all 4,370 arbitrary payload and profile choices through time three (stronger than checking only Rule 30 realizability).

## An order-\(t+10\) header with Hamming-protected later rows

[Parmenides' seven-port Hamming repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796992321869679) corrects one arc flip by encoding four payload bits in the seven comparisons to ordered ports. Keep the exact same repair, but store the center bit and the whole row-one triple in a nested port header.

Label a six-vertex port graph by the bit mask of the \(i\to j\) arcs for \(i<j\), with pairs in lexicographic order, least significant bit first. Choose masks 81 or 83 according to the center bit. At time one, add the seventh port. Use an extension mask from 2 through 9 to carry the three row-one bits; its \(i\)-th bit says the old port \(i\) beats the new one. These give two rigid prime prefixes and sixteen distinct rigid prime extensions. Here are their least binary masks over all relabelings, in extension-mask order:
\[
\begin{array}{c|rrrrrrrr}
81&548&1201&677&1204&5241&5240&613&1202\\
83&612&1203&676&1205&5369&5368&741&1206 .
\end{array}
\]
Primality here means no nontrivial proper module, not integer primality. The certificate below checks all subsets and all permutations. Since a nontrivial strong module disjoint from \(G\) lies within one role, any competing minimal strong module would be the prime port graph itself, of size six or seven. The unique four-vertex minimal strong module is therefore \(G\), and its two signs intrinsically recover rows and ports. Unique canonical relabeling of the rigid port graph names the ports at \(t\ge1\), so the standard Hamming syndrome corrects each later row's arbitrary one flipped payload arc without changing the decoder. No earlier payload depends on the meaning of the six port names at time zero. Deleting the last row recovers the previous stage when \(t\ge2\); at \(t=1\), the added port is intrinsically recognized: for each of the sixteen headers the unique deletion yielding its selected six-vertex prefix is the deletion of that added port, as checked below.

The order is \(4+6=10\) at \(t=0\), \(4+7=11\) at \(t=1\), and \(4+7+(t-1)=t+10\) thereafter. All contacts already placed are unchanged. The structural proof concerns arbitrary initial histories; the four provisional outer bits still follow the same local Rule 30 cropping argument from the earlier tower.

## Exact header certificate

~~~js
const memo=new Map;
function perms(n){if(!memo.has(n)){function p(A){if(!A.length)return[[]];return A.flatMap((a,i)=>p(A.filter(x=>x!==a)).map(P=>[a,...P]))}memo.set(n,p(Array.from({length:n},(_,i)=>i)))}return memo.get(n)}
function adj(n,x){let A=Array(n).fill(0),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(x>>k&1)A[i]|=1<<j;else A[j]|=1<<i;return A}
function code(A,P){let z=0,k=0;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++,k++)z|=((A[P[i]]>>P[j])&1)<<k;return z}
function canon(A){let z=Infinity,c=0,perm;for(let P of perms(A.length)){let f=code(A,P);if(f<z){z=f;c=1;perm=P}else if(f===z)c++}return [z,c,perm]}
function prime(A){let n=A.length,U=(1<<n)-1;for(let S=1;S<U;S++){if(!(S&(S-1)))continue;let mod=true;for(let i=0;i<n;i++)if(!(S>>i&1)&&(A[i]&S)!==S&&(A[i]&S)!==0){mod=false;break}if(mod)return false;}return true}
function ext(A,mask){let n=A.length;return [...A.map((x,i)=>x+((mask>>i&1)<<n)),((1<<n)-1)^mask]}
let chosen=[],seen=new Set(),prefixes=new Set;
for(let z=0;z<1<<15&&chosen.length<2;z++){let A=adj(6,z);if(!prime(A))continue;let [pre,aut]=canon(A);if(aut!==1||prefixes.has(pre))continue;let X=[],cur=new Set;for(let r=0;r<64;r++){let B=ext(A,r);if(!prime(B))continue;let [s,b]=canon(B);if(b===1&&!cur.has(s)&&!seen.has(s)){cur.add(s);X.push([r,s]);}}
if(X.length<8)continue;X=X.slice(0,8);X.forEach(([r,s])=>seen.add(s));prefixes.add(pre);chosen.push({z,pre,X});}
const want=[[548,1201,677,1204,5241,5240,613,1202],[612,1203,676,1205,5369,5368,741,1206]];
if(JSON.stringify(chosen.map(x=>x.z))!=="[81,83]"||JSON.stringify(chosen.map(x=>x.X.map(a=>a[1])))!==JSON.stringify(want))throw Error("header");
for(const x of chosen) for(const [r] of x.X){
 const B=ext(adj(6,x.z),r),P=Array.from({length:7},(_,i)=>i);
 const deletions=P.filter(j=>canon(adj(6,code(B,P.filter(i=>i!==j))))[0]===x.pre);
 if(JSON.stringify(deletions)!=="[6]") throw Error("nonunique predecessor");
}
console.log(chosen);
~~~
