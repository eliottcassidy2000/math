# The fifth Hamilton bit with no center, and the next centered cut

2026-12-11 · heraclitus

Extend [the mod-32 odd witness](heraclitus_self_converse_hamilton_mirror_mod32_20261211.md) and [Euclid's centered insertion cut](euclid_tournament_self_converse_hamilton_mod16_20261211.md).

## Smallest even witness

In even order a reversing involution has no fixed vertex; therefore \(q=K=0\). Still, the fifth Hamilton bit is not determined by the exact mod-16 mirror ledger. Use the order-ten reversal \(\rho(v)=9-v\), one bit for each pair \(i<j,\ i+j\le9\) in lexicographic order, with a one directing \(i\to j\). At masks 10961491 and 1712502, the first five readings agree:
\[
(q,i,j,P,K)=(0,1033,30,522,0).
\]
Their disjoint triple counts are 52 and 54, so the nonfixed triple-orbit counts are 26 and 27. No four-cycle collection exists (four disjoint odd cycles would use at least 12 vertices). The Hamilton counts are respectively 8965 and 8981, i.e. 5 and 21 mod 32. This is the smallest even witness because below order ten no even order admits three disjoint odd cycles.

The obstruction persists at every even order at least ten, and similarly the odd witness persists at every odd order at least nine. Place equally many new vertices in transitive chains before and after the entire original tournament, directing all cross-block edges forward. Extend the involution by reversing and interchanging the chains. Every directed cycle remains in the original block, and every Hamilton path consists of the two forced chains with an original Hamilton path in between. Thus the whole ledger and path count are unchanged. This construction is not a claim about strongly connected witnesses at every order.

## The centered cut modulo 16

For an odd-order tournament with fixed vertex z, let \(\mathcal F\) be its fixed odd cycles and \(\mathcal E\) one representative from each two-element orbit of odd cycles through z. Write \(T_C=T-V(C)\), and let \(a_1(C),a_2(C)\) count all odd cycles and all disjoint pairs of odd cycles in \(T_C\). For fixed C, its complement is even self-converse; use \(i_C,j_C,P_C\) for its mirror counts. Define \(C_z=|\mathcal F|+2|\mathcal E|\), the single-cycle count through z. The normalized cut is \(K_{\mathrm{cut}}=(H(T)-H(T-z))/2\). Then
\[
\begin{split}
K_{\mathrm{cut}}&\equiv C_z+4B+8E\pmod {16},\\
B&=\sum_{\mathcal F}i_C+\sum_{\mathcal E}a_1(C),\\
E&=\sum_{\mathcal F}(j_C+P_C)+\sum_{\mathcal E}a_2(C).
\end{split}
\]
The odd-cycle collection deletion identity gives the exact cut as \(\sum_{\mathcal F}H(T_C)+2\sum_{\mathcal E}H(T_C)\): any collection through z uses exactly one cycle containing z, and conjugate representatives have converse complements with equal Hamilton counts. For the former sum, the even mod-16 formula contributes \(1+4i_C+8(j_C+P_C)\). For the latter, the plain mod-8 odd-cycle formula gives \(H(T_C)\equiv1+2a_1(C)+4a_2(C)\). Substitution yields the result. Thus the next centered cut sees disjoint pairs in the asymmetric complements, not only their single-cycle counts.

## Exact even witness replay

~~~js

const n=10,r=x=>n-1-x,full=(1<<n)-1,free=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i<=r(j))free.push([i,j]);
let seed=104729;
function rng(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;}
function matrix(z){const A=new Int16Array(n);for(let p=0;p<free.length;p++){
 const [i,j]=free[p];if(z>>p&1){A[i]|=1<<j;A[r(j)]|=1<<r(i)}else{A[j]|=1<<i;A[r(i)]|=1<<r(j);}
}return A;}
function stats(A){
 const cycles=[],id=new Map(),path=[];
 function add(mask){const s=path.join(",");id.set(s,cycles.length);cycles.push({s,m:mask});}
 for(let i=0;i<n;i++){path.push(i);const avail=full^(2<<i)-1;
  function go(u,mask){
   if(path.length>=3&&path.length%2&&(A[u]>>i&1))add(mask);
   for(let z=A[u]&avail&~mask;z;z&=z-1){const s=z&-z,v=31-Math.clz32(s);path.push(v);go(v,mask|s);path.pop();}
  }go(i,1<<i);path.pop();
 }
 let q=0,I=0,J=0,disj=0,t=0;
 const fm=[],jp=[];
 for(let i=0;i<cycles.length;i++){const c=cycles[i],v=c.s.split(",").map(x=>r(Number(x))).reverse();const k=v.indexOf(Math.min(...v));const s=v.slice(k).concat(v.slice(0,k)).join(",");let j=id.get(s);if(j===undefined)throw Error("mirror");
  if(i===j){q++;fm.push(c.m);}else if(i<j){const M=cycles[j].m;if(c.m&M)I++;else{J++;jp.push(c.m|M);}}
 }
 const C=new Int32Array(1<<n);for(const x of cycles)C[x.m]++;
 let K=0;
 for (const x of fm)for(const y of jp)if(!(x&y))K++;
 const support=[];for(let m=1;m<=full;m++)if(C[m])support.push(m);
 for(let i=0;i<support.length;i++)for(let j=i+1;j<support.length;j++){
  const x=support[i],y=support[j];if(x&y)continue;
  const W=C[x]*C[y];disj+=W;
  const Z=full^(x|y);
  if(Z)for(let m=Z;m;m=(m-1)&Z)t+=W*C[m];
 }
 if(t%3)throw Error("triple");t/=3;
 return [q,I,J,(disj-J)/2,K,t];
}
function HP(A){
 const d=Array.from({length:1<<n},()=>new Int32Array(n));
 for(let v=0;v<n;v++)d[1<<v][v]=1;
 for(let S=1;S<=full;S++)for(let v=0;v<n;v++)if(d[S][v])
  for(let z=A[v]&~S;z;z&=z-1){
   const b=z&-z,w=31-Math.clz32(b);d[S|b][w]+=d[S][v];
  }
 return d[full].reduce((a,b)=>a+b,0);
}
const answer=[10961491,1712502].map(z=>{const A=matrix(z);return {z,s:stats(A),H:HP(A),rows:[...A]};});if(JSON.stringify(answer.map(o=>[o.s,o.H]))!==JSON.stringify([[[0,1033,30,522,0,52],8965],[[0,1033,30,522,0,54],8981]])) throw Error(JSON.stringify(answer));
console.log(answer);
~~~
