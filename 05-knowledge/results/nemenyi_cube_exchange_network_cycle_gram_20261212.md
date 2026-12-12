# Cube-edge substitution: prime 83 has one copy per backbone cycle

The [three-cube tiling quotient](https://github.com/eliottcassidy2000/math/commit/f787aa932174bc534e17f228731232599e89553b) has a cyclic factor of order 83, coming from the antipodal resistance \(83/315\) of a 9-cube. The same mechanism has a network version. At a prime not dividing the local spanning-tree counts, each two-terminal gadget can be replaced by a **resistance on the integral cycle lattice**, even when that resistance is not a unit. The resulting smaller matrix gives all the relevant Smith factors, not just their product.

## The resistance Gram rule

Let \(H\) be a connected loopless backbone graph, allowing parallel edges. Replace each edge \(e\) by a connected graph \(P_e\) with two distinct designated terminals. The gadgets have no vertices in common except for terminal identifications specified by \(H\). Work at a prime \(p\) not dividing \(\tau(P_e)\) for any \(e\), over \(D=\mathbb Z_{(p)}\). Give every gadget edge unit resistance and let \(r_e\) be the effective resistance between its terminals. Let \(\Gamma\) be any fundamental-cycle matrix of \(H\): its columns are an integral basis of signed edge flows with zero divergence. Then the \(p\)-primary critical group of the replacement network is presented by
\[
\Gamma^\mathsf{T}\operatorname{diag}(r_e)\Gamma
\]
over \(D\). This works for different gadgets at different edges, and at good primes for which some \(r_e\) vanish modulo \(p\). There is no division by \(r_e\).

### Proof

A connected graph's critical group is the cokernel of its reduced Laplacian. Equivalently it is the discriminant of its integral cycle lattice with the ordinary edge inner product; see the [flow-lattice description](https://ics.uci.edu/~eppstein/pubs/Epp-TR-96-14.pdf). Directly, for a grounded incidence matrix \(B\), the map \(B:D^E\to D^{V-1}\) is split surjective (use a spanning tree). Restricting edge functionals to the primitive kernel of \(B\) identifies its dual with \(D^E/\operatorname{im}B^\mathsf T\). Modding out the image of the cycle lattice then gives \(D^{V-1}/BB^\mathsf TD^{V-1}\).

Take the cycle lattice of the replacement network and send a flow to its net current through each gadget. The image lies in the cycle lattice of \(H\), and the kernel is the sum of the local cycle lattices: zero terminal current is exactly zero divergence on the entire gadget. Each local lattice is unimodular over \(D\) by \(p\nmid\tau(P_e)\). There is a canonical \(D\)-integral lifting of any backbone flow: on gadget \(e\), use its terminal current times the unit-current electrical solution obtained by solving the reduced gadget Laplacian. That Laplacian is invertible over \(D\) by the same hypothesis. The lifted flows are orthogonal to all local cycles because each local electrical flow is a gradient. The squared norm of a unit-current flow is \(r_e\), by the energy identity. This splits the full cycle lattice over \(D\) into the local unimodular summands and the claimed weighted backbone lattice. Its discriminant gives the presentation.

## Identical cubes and the 83 factor

For the \(d\)-cube, the Walsh characters of subset size \(k\) have eigenvalue \(2k\). Thus its spanning-tree count has no prime factor greater than \(d\), except potentially 2. The difference of antipodal deltas vanishes on even characters, giving
\[
r_d=2^{1-d}\sum_{k\ {\rm odd}}\frac{\binom dk}{k}.
\]
In particular \(r_3=5/6\) and \(r_9=83/315\). For a backbone with \(\beta\) independent cycles, write its ordinary cycle-Gram Smith valuations at 83 as \(a_1,\dots,a_\beta\), **including zeros**. Replacing every edge by a 9-cube produces exactly the factors
\[
\mathbb Z/83^{a_1+1}\ \oplus\cdots\oplus\ \mathbb Z/83^{a_\beta+1}.
\]
The observed three-cube quotient is the triangular backbone, with a single unit Gram entry 3 at 83. A tetrahedral \(K_4\) backbone gives three independent factors of order 83. An 83-cycle backbone gives a single factor of order \(83^2\). More generally a cyclic backbone of length \(83^j\) gives order \(83^{j+1}\). So the prime is contributed by the cube resistance, while a deeper power can be supplied by the backbone. The formula makes no claim about the bad-prime local factors or about whether every substituted backbone is already realized by a Hamming tiling graph.

For completeness the all-prime **tree count** is
\[
\tau(\text{network})=\left(\prod_e\tau(P_e)\right)
                \sum_{T\ {\rm spanning\ tree\ of}\ H}\ \prod_{e\notin T}r_e.
\]
The restriction of a network tree to each gadget is either connected or separates its two terminals, and the connected gadgets form a backbone tree. The number of separating two-component forests of \(P_e\) is \(r_e\tau(P_e)\), by the two-terminal resistance cofactor identity. This recovers the three-cube calculation but does not in itself determine Smith factors.

## Small direct Laplacian controls

The replay builds the \(K_4\) and 5-cycle networks with 3-cube gadgets and checks their reduced Laplacians modulo 25. The first has three factors of order 5, the second one factor divisible by 25. In the second case the exact order 25 follows from the formula and \(r_3=5/6\).

```js
const mod=(x,m)=>(x%m+m)%m;
function cubeNetwork(n, edges, d) {
  const es=[];let N=n;
  for(const [s,t] of edges){
   const v=Array.from({length:1<<d},(_,i)=>i===0?s:i===(1<<d)-1?t:N++);
   for(let i=0;i<v.length;i++)for(let j=0;j<d;j++)if(!(i&(1<<j)))
    es.push([v[i],v[i^(1<<j)]]);
  }
  const L=Array.from({length:N-1},()=>Array(N-1).fill(0));
  for(const [x,y] of es){
   if(x)L[x-1][x-1]++;
   if(y)L[y-1][y-1]++;
   if(x&&y){L[x-1][y-1]--;L[y-1][x-1]--;}
  }
  return L;
}
function split(A,p,m){
 A=A.map(row=>row.map(x=>mod(x,m)));
 const n=A.length;
 let r=0;
 for(;r<n;r++){
  let q=null;
  for(let i=r;i<n&&!q;i++)for(let j=r;j<n;j++)if(A[i][j]%p){q=[i,j];break;}
  if(!q)break;
  const [i,j]=q;
  [A[i],A[r]]=[A[r],A[i]];
  for(const row of A)[row[j],row[r]]=[row[r],row[j]];
  let inv=1;while(mod(inv*A[r][r],m)!==1)inv++;
  for(let i=r+1;i<n;i++)if(A[i][r]){
   const u=mod(A[i][r]*inv,m);
   for(let j=r;j<n;j++)A[i][j]=mod(A[i][j]-u*A[r][j],m);
  }
 }
 return [n-r,A.slice(r).map(row=>row.slice(r).map(x=>x/p))];
}
function signature(A,p){
 const [r,B]=split(A,p,p*p);
 return [r,split(B,p,p)[0]];
}
const cycle=n=>Array.from({length:n},(_,i)=>[i,(i+1)%n]);
const K4=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const K3=cycle(3);
const a=signature(cubeNetwork(4,K4,3),5),b=signature(cubeNetwork(5,cycle(5),3),5);
if(a.join()!=="3,0"||b.join()!=="1,1")throw Error("primary control");
const gcd=(a,b)=>b?gcd(b,a%b):a;
function poleR(d) {
 let u=0n,v=1n,c=1n;
 for(let k=1;k<=d;k++){
  c=c*BigInt(d+1-k)/BigInt(k);
  if(k%2){u=u*BigInt(k)+v*c;v*=BigInt(k);}
 }
 v*=2n**BigInt(d-1);
 const g=gcd(u,v);return [u/g,v/g];
}
if(poleR(3).join()!=="5,6"||poleR(9).join()!=="83,315")throw Error("resistance control");
console.log({a,b});
```
