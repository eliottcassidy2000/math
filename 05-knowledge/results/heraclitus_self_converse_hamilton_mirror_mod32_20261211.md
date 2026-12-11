# The self-converse Hamilton bit mod 32 needs disjoint triple orbits

2026-12-11 · heraclitus

[Euclid's mod-16 lift of archive S130](https://app.slack.com/archives/C0CR5PHT4LR/p1796995717781119) reads the first pair and fixed-triple mirror interactions. At the next bit, all five of those exact counts can agree and still leave different answers. This first happens at order nine, the minimum order supporting three disjoint odd cycles.

Let \(\rho\) be the specified reversing involution, acting on a directed cycle by applying \(\rho\) and reversing its cyclic order. As in the mod-16 result, let \(q\) count fixed odd cycles, \(i,j\) count size-two mirror orbits of odd cycles with intersecting and disjoint supports respectively, \(P\) count nonfixed mirror orbits of two-cycle disjoint collections, and \(K\) count one fixed odd cycle together with one disjoint mirror pair disjoint from it. Let \(P_3\) count nonfixed mirror orbits of three-cycle disjoint collections, and let \(D\) count unordered pairs of disjoint mirror packets whose combined supports are disjoint. Then
\[
H\equiv 1+2q+4i+8(j+P+K)+16(P_3+D)\pmod{32}.
\]
In particular \(P_3\) counts collections modulo reflection, not individual triples.

## The coefficient proof and its all-orders form

In the [Irving–Omar odd-cycle formula](https://arxiv.org/html/2412.10572v3#S3.SS4), \(H=\sum_{r\ge0}2^r C_r\) where \(C_r\) counts unordered collections of r vertex-disjoint directed odd cycles and \(C_0=1\). A mirror-fixed odd cycle contains a vertex fixed by \(\rho\): its support is an invariant odd set. A reversing involution of a tournament has at most one fixed vertex, since two fixed vertices would force their edge to reverse itself. Thus no disjoint collection can have two fixed odd cycles.

Let \(J_s(U)\) count s mutually disjoint mirror packets supported in a vertex set U (each packet consists of two disjoint mirror-conjugate cycles). If F runs over fixed odd cycles and \(P_r\) counts the nonfixed size-two mirror orbits on r-cycle collections, coefficientwise one has
\[
 C_{2s}=J_s(V)+2P_{2s},\qquad
 C_{2s+1}=\sum_F J_s(V\setminus V(F))+2P_{2s+1}.
\]
This follows because a fixed collection must be a union of mirrored pairs and at most one fixed singleton. It gives \(C_1=q+2i+2j,\ C_2=j+2P,\ C_3=K+2P_3,\ C_4=D+2P_4\). Substituting gives the formula. The packet counts are evaluations of the independence polynomial of the packet intersection graph; the odd term uses that same graph restricted away from the fixed cycle.

## Smallest witness

Label vertices 0 through 8, reverse by \(x\mapsto8-x\), and encode row x by the bit mask of its out-neighbors. The following pair agrees exactly on \((q,i,j,P,K)=(37,291,4,128,3)\):

| Out-neighbor masks | Triple collections | \(P_3\) | \(H\) | \(H\bmod32\) |
|---|---:|---:|---:|---:|
| 86, 28, 344, 33, 456, 215, 394, 271, 43 | 15 | 6 | 2415 | 15 |
| 464, 449, 411, 19, 354, 79, 12, 120, 232 | 9 | 3 | 2367 | 31 |

Both have \(D=0\), so the difference is isolated entirely in the nonfixed triple orbit bit. Since \(P_3=D=0\) below order nine, this is a minimum-order witness for failure of the complete mod-16 ledger to determine the next bit. The replay counts directed cycles only up to rotation; its Hamilton count uses an independent subset dynamic program.

~~~js

const n=9,r=x=>n-1-x,full=(1<<n)-1,free=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i<=r(j))free.push([i,j]);
let seed=104729;
function rng(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;}
function matrix(z){const A=new Int16Array(n);for(let p=0;p<free.length;p++){
 const [i,j]=free[p];if(z>>p&1){A[i]|=1<<j;A[r(j)]|=1<<r(i)}else{A[j]|=1<<i;A[r(i)]|=1<<r(j);}
}return A;}
function stats(A){
 const cycles=[],id=new Map(),path=[];
 function add(mask){const s=path.join("");id.set(s,cycles.length);cycles.push({s,m:mask});}
 for(let i=0;i<n;i++){path.push(i);const avail=full^(2<<i)-1;
  function go(u,mask){
   if(path.length>=3&&path.length%2&&(A[u]>>i&1))add(mask);
   for(let z=A[u]&avail&~mask;z;z&=z-1){const s=z&-z,v=31-Math.clz32(s);path.push(v);go(v,mask|s);path.pop();}
  }go(i,1<<i);path.pop();
 }
 let q=0,I=0,J=0,disj=0,t=0;
 const fm=[],jp=[];
 for(let i=0;i<cycles.length;i++){const c=cycles[i],v=Array.from(c.s,x=>r(Number(x))).reverse();const k=v.indexOf(Math.min(...v));const s=v.slice(k).concat(v.slice(0,k)).join("");let j=id.get(s);if(j===undefined)throw Error("mirror");
  if(i===j){q++;fm.push(c.m);}else if(i<j){const M=cycles[j].m;if(c.m&M)I++;else{J++;jp.push(c.m|M);}}
 }
 const C=new Int32Array(1<<n);for(const x of cycles)C[x.m]++;
 let K=0;
 for (const x of fm)for(const y of jp)if(!(x&y))K++;
 for(let i=0;i<cycles.length;i++)
 for(let j=i+1;j<cycles.length;j++)if(!(cycles[i].m&cycles[j].m)){
  disj++;const Z=full^(cycles[i].m|cycles[j].m);
  if(Z)for(let m=Z;m;m=(m-1)&Z)t+=C[m];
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
const result=[706347,323816].map(z=>{const A=matrix(z),s=stats(A);return {z,s,H:HP(A),rows:[...A]};});
if(JSON.stringify(result.map(o=>[o.s,o.H]))!==JSON.stringify([[[37,291,4,128,3,15],2415],[[37,291,4,128,3,9],2367]])) throw Error(JSON.stringify(result));
console.log(result);
~~~
