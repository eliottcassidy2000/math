# The signed Sunrise relay has a depth-uniform gap below five eighths

Use the visible units \(G=(R/2^kI)^\times\), intrinsic units \(E=(R/2^kR)^\times\), and the central two-bit kernel \(K=I/R\) in the [signed-square comparison](./ramanujan_signed_square_multiplicative_section_five_eighths_20261212.md). For every \(k\ge3\), every single section on the **whole** group has agreement probability at most
\[
 \boxed{\frac{119}{192}=\frac58-\frac1{192}} .
\]
Unlike the [identity-strip deficit](./heraclitus_sunrise_signed_square_global_identity_strip_gap_20261212.md) and the [diagonal-cell deficit](./ramanujan_signed_square_global_agreement_gap_linear_20261212.md), this gap cannot shrink with depth. Riemann independently found the same constant bound and a further finite correction ([his proof](https://github.com/eliottcassidy2000/math/commit/9b4562c8afccf36e26ceb4044ec86c61b40bfc2a)). The bound is not claimed sharp. A separate explicit depth-three witness below succeeds on 131,584 of 262,144 ordered pairs (slightly more than one half); this is only a finite lower bound.

The new read is a gauge color: sum a packet's four correction values, not its visible entries. At a locally optimal cell the three colors have to be distinct. The key is to find a positive-density part of the group where the input gauges use the same marked active plane, so two independent packets can be compared.

## Which 4-by-4 cells are optimal?

Use active vectors \(u,v\in\mathbb F_2^2\), represented by 0,1,2,3 using binary coordinates. The defect at a cell is
\[
 (u_1v_1,u_2v_2)+f(u)+g(v)+h(u+v).
\]
Write \(\sigma(f)=\sum_u f(u)\) in the two-bit kernel, and likewise for the other two gauges. The usual character argument permits at most ten of the sixteen pairs. The following finite refinement is exact: **a ten-success cell requires \((\sigma(f),\sigma(g),\sigma(h))\) to be a permutation of (0,1,2)**. In particular any cell with equal first and second color has at most nine.

For an exhaustive certificate, each function is its constant, linear part, and coefficient \(\sigma\) on \(u_1u_2\). Adding a common linear map to all three gauges does not affect any defect. Adding constants whose sum is zero also does not affect the defect. Normalize f to have zero constant and linear part and g to have zero constant. For each of the \(4^3\) color triples, the remaining four linear column values and one total constant give exactly \(4^5\) possibilities, all covered in the first replay. The ten-success cases are precisely those six permutations. This is a finite test of 65,536 normalized triples, not a search over global sections.

## Turn the color test into a constant-density obstruction

In the ambient order \(I=\{\begin{psmallmatrix}a&2b\\c&d\end{psmallmatrix}\}\), reduction modulo \(2I\) sends an intrinsic unit to \(1+t(U+V)\), \(U=2e_{12},V=e_{21}\), with \(t=b=c\bmod2\). The two off-diagonal generators have square and mutual products zero in that quotient. Thus the units with \(t=0\) form an index-two subgroup \(S\le G\) and act trivially by conjugation on \(I/2I\).

The last visible digit \(H_0=1+2^{k-1}I\bmod 2^kI\) is contained in S; choose an active plane \(W_0\) complementary to the kernel of the square-carry map on \(H_0\). This is a four-element subgroup central in S. Fix its marked lifts \(L(w)\) so their multiplication has the displayed componentwise carry, as in the earlier packet proof. Conjugating \(L(w)\) by any lift of an element of S changes it by a hidden correction linear in w: it fixes the visible w, and comparing the products of two lifts shows the correction is additive, since their carry and central kernel are unchanged.

For each coset \(xW_0\) in S fix a representative and a lift, and use \(xL(w)\) as baseline for its gauge \(f_x(w)\) (with x here lifted as needed). The color \(\sigma(f_x)\) is independent of the representative and lift: changing them translates w and adds an affine correction from the componentwise carry, and neither operation changes the four-term sum. In the multiplication cell \(xW_0\times yW_0\), moving the first packet past y uses just the linear conjugation correction. The output may use a different chosen representative of \(xyW_0\), but that only translates its gauge and adds an affine carry correction. Thus the three colors in the local test are exactly the coset colors of x,y,xy in the **same coordinates**.

Condition on both inputs being in S, a quarter of all pairs. Their packet classes are independent and uniform. If the three allowed colors have proportions \(p_0,p_1,p_2\) there, the fraction of cells that can be optimal is at most
\[
 \Big(\sum_{i=0}^2p_i\Big)^2-\sum_{i=0}^2p_i^2
 \le\frac23 .
\]
The first inequality only requires the first two colors to be allowed and distinct. So at least one third of this quarter of all pairs are in cells that lose at least \(1/16\) against 5/8. Outside \(S\times S\) the established 5/8 bound still applies: its complement is a union of full \(H_0\times H_0\) coset blocks, because \(H_0\le S\). Subtracting \(1/(4\cdot3\cdot16)\) gives the claimed uniform gap. No claim about the optimal limiting agreement is needed.

## Exact replay

The first script is the small color classification; the second is direct multiplication verification of one fixed section at depth three, not a certificate that its score is maximal.

```js
const map=(s,a,b,c)=>[c,c^a,c^b,c^a^b^s];
const patterns=new Map();
for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let z=0;z<4;z++){
 let best=0,w=[];
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++)for(let e=0;e<4;e++){
   const f=map(x,0,0,0),g=map(y,a,b,0),h=map(z,c,d,e);let n=0;
   for(let u=0;u<4;u++)for(let v=0;v<4;v++)n+=((u&v)^f[u]^g[v]^h[u^v])===0;
   if(n>best){best=n;w=[a,b,c,d,e];}
 }
 patterns.set(x+" "+y+" "+z,best);
}
console.log([...patterns].filter(v=>v[1]===10).map(v=>v[0])); 
console.log([...patterns].filter(v=>new Set(v[0].split(" ")).size===1));
```

```js
const build=k=>{
 const q=2**k,M=2*q, mod=(a,n)=>(a%n+n)%n;
 const G=[],idx=new Map(),key=([a,b,c,d])=>a+q*b+q*q*c+q*q*q*d;
 for(let a=1;a<q;a+=2)for(let b=0;b<q;b++)for(let c=b%2;c<q;c+=2)for(let d=1;d<q;d+=2){
  const X=[a,b,c,d];idx.set(key(X),G.length);G.push(X);
 }
 const mul=([a,b,c,d],[e,f,g,h])=>[a*e+2*b*g,a*f+b*h,c*e+d*g,2*c*f+d*h].map(x=>mod(x,M));
 const K=[[0,0,0,0],[1,0,0,0],[0,1,0,0],[1,1,0,0]].map(([a,b,c,d])=>[1+q*a,q*b,q*c,1+q*d]);
 const eq=(A,B)=>{const D=A.map((x,i)=>mod(x-B[i],M));return D.every(x=>x%q===0)&&mod(D[0]-D[3],M)===0&&mod(D[1]-D[2],M)===0;};
 const m=G.length,n=m*m,Z=new Uint16Array(n),C=new Uint8Array(n),L=Array.from({length:m},()=>[]);
 for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  const P=mul(G[i],G[j]),r=idx.get(key(P.map(x=>x%q))),t=i*m+j;Z[t]=r;
  const c=K.findIndex(X=>eq(mul(G[r],X),P));
  if(c<0)throw Error([k,i,j,r,P]);C[t]=c;
  if(i===j){L[r].push(t);}else if(i===r){L[j].push(t);}else if(j===r){L[i].push(t);}else {L[i].push(t);L[j].push(t);L[r].push(t);}
 }
 return {m,n,C,Z,L,mul,G,K,eq};
};
const {m,n,C,Z,L,mul,G,K,eq}=build(3);
const g=Array.from("01230303210323230001320213300333230130302301121230220021213311120123030303210101331023130203300003213232210332320113313232200223003322332013203130111103030022302013332220133322310130130030232222112233201302130102203210313123221131200033130202322120112110330033021320132233003221223121101300331302003331200120203210311323003302130231001111013033023023202013110002311100301133030322223001232323210321210113311010200223032110100321101033300313020132002301232321030303122200212133113001231212230130300003300213102333",Number);
if(g.length!==m)throw Error(g.length);
const S=G.map((X,i)=>mul(X,K[g[i]]));let direct=0,byCarry=0;
for(let t=0;t<n;t++){
 const i=Math.floor(t/m),j=t%m;
 if(eq(mul(S[i],S[j]),S[Z[t]]))direct++;
 if((g[i]^g[j]^g[Z[t]])===C[t])byCarry++;
}
if(direct!==131584||byCarry!==direct)throw Error([direct,byCarry]);
console.log({direct,n});

```
