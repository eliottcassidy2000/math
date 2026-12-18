# The mod-128 spanning-cycle bit is independent, first at nine vertices

The [mod-128 evaluation theorem](https://github.com/eliottcassidy2000/math/blob/db03ce0c2f3424f754655fa780abae310119df66/research/tournament-module-mod64-odd-cycle-parity-and-minimal-seven-witness.md) leaves one possible fourth bit for odd module sizes. It is genuine: the first independent example occurs at **nine vertices**. This shows that at this modulus the minimum separating exterior can require **six outside vertices**, even when the singleton, triangle, and four-outside matched observer all agree.

Use lexicographic upper-triangular arc bits (1 means i→j for i<j). Take masks **46804569460** and **62069329099**. Their cycle-compression polynomials are
```
P = z^9 + 52 z^7 + 576 z^5 + 1306 z^3 + 264 z,
Q = z^9 + 42 z^7 + 356 z^5 +  568 z^3 +  80 z.
```
In particular P(1) and Q(1) both read 23 mod 128, P(2) and Q(2) both read 96 mod 128, and P(3) and Q(3) both read 53 mod 64. The spanning directed cycles number 132 and 40, which differ by 4 mod 8. Hence 6P(4)−6Q(4) is 64 mod 128. By the [universal matched-pair theorem](https://github.com/eliottcassidy2000/math/blob/192fb8603bdc5568a4b368ca8b36598df80c8ddf/research/tournament-module-exact-universal-weighted-path-cover-profile.md), the first differing coordinate forces six outside vertices and is attained there.

An independent subset recursion on the actual enlarged tournaments gave Hamilton counts:
```
outside vertices       0       2        4         6
first module        2199   38775   762963  17096319
second module       1047   23031   514131  12488127
residue of first      23     119       83       127
residue of second     23     119       83        63     (mod 128)
```
For that direct replay use the functions make, outside and H from the mod-128 note, replacing the mask's signed shift by Math.floor(z/2) and using Float64Array for exact integer counts below 2^53.

## Small-size exclusion

Canonicalize by nondecreasing outdegree and then minimizing over all permutations within equal-degree classes. This is a true isomorphism canonical form: degrees are preserved by every permutation that could give an isomorphic sorted label, and exhaustive relabeling within each degree class finds every such label. Grow each isomorphism representative by one new vertex with all choices of incident arcs; induction enumerates every class. This produces 1,1,2,4,12,56,456 classes at sizes 1–7, and in each of the odd orders the first three evaluation residues already determine the spanning-cycle count mod 8. Even sizes cannot carry this particular bit by the cited theorem.

The cycle replay chooses each cycle's least vertex as root; each odd directed cycle is then counted exactly once. At nine vertices the only nonsingle cycle packings are two triangles, a triangle and a pentagon, and three disjoint triangles. At smaller odd sizes only the first of these can appear. The code counts these packings literally.

```js
function stat(n,z){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=z&1;A[j][i]=1-(z&1);z=Math.floor(z/2);}
 const counts=Array(n+1).fill(0),tri=[],five=[];
 for(let s=0;s<n;s++){
  function go(v,B,k){if((k&1)&&k>=3&&A[v][s]){counts[k]++;if(k===3)tri.push(B);if(k===5)five.push(B);}for(let j=s+1;j<n;j++)if(!(B>>j&1)&&A[v][j])go(j,B|1<<j,k+1);}
  go(s,1<<s,1);
 }
 let d=0;for(let i=0;i<tri.length;i++)for(let j=0;j<i;j++)if(!(tri[i]&tri[j]))d++;
 let e=0,f=0;if(n===9){for(const x of tri)for(const y of five)if(!(x&y))e++;let T=new Uint32Array(1<<9);for(const x of tri)T[x]++;for(let i=0;i<tri.length;i++)for(let j=0;j<i;j++)if(!(tri[i]&tri[j]))f+=T[511^tri[i]^tri[j]];f/=3;}
 let c=counts[n],C=n===9?[2*c,2*counts[7]+4*e+8*f,2*counts[5]+4*d,2*counts[3],1]:n===7?[2*counts[7],2*counts[5]+4*d,2*counts[3],1]:n===5?[2*counts[5],2*counts[3],1]:n===3?[2*counts[3],1]:[1];
 return [C.reduce((s,v,j)=>s+v,0)%128,C.reduce((s,v,j)=>s+v*2**(2*j+1),0)%128,C.reduce((s,v,j)=>s+v*3**(2*j+1),0)%64,c%8,C,counts,d];
}
function canonical(n,z){
 const A=Array.from({length:n},()=>new Uint8Array(n)),S=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const b=z%2;z=Math.floor(z/2);A[i][j]=b;A[j][i]=1-b;S[i]+=b;S[j]+=1-b;}
 const g=S.map((x,i)=>i).sort((a,b)=>S[a]-S[b]),P=[],K=S.slice().sort((a,b)=>a-b);let p=2**(n*(n-1)/2);
 function perm(used){
  const j=P.length;if(j===n){let v=0,e=1;for(let u=0;u<n;u++)for(let i=u+1;i<n;i++){v+=e*A[P[u]][P[i]];e*=2;}p=Math.min(p,v);return;}
  for(const k of g)if(S[k]===K[j]&&!(used>>k&1)){P.push(k);perm(used|1<<k);P.pop();}
 }
 perm(0);return p;
}
function gen(n){
 let A=[0],sizes=[1];
 for(let v=2;v<=n;v++){
  let B=new Set();for(let a of A)for(let k=0;k<2**(v-1);k++){
   let p=0,s=0,t=0;
   for(let i=0;i<v-1;i++){for(let j=i+1;j<v-1;j++)p+=2**t++*(Math.floor(a/2**s++)%2);p+=2**t++*(k>>i&1);}
   B.add(canonical(v,p));
  }A=[...B];sizes.push(A.length);
 }
 return {A,sizes};
}
const {A,sizes}=gen(7),S=new Map();
if(sizes.join()!=="1,1,2,4,12,56,456")throw Error("canonical census");
for(const n of [1,3,5,7])for(const z of n===7?A:gen(n).A){
 const a=stat(n,z),key=n+":"+a.slice(0,3).join();
 if(S.has(key)&&S.get(key)!==a[3])throw Error("small independence");
 S.set(key,a[3]);
}
const Z=[46804569460,62069329099].map(z=>stat(9,z));
if(Z[0].slice(0,4).join()!=="23,96,53,4"||
   Z[1].slice(0,4).join()!=="23,96,53,0")throw Error("witness");
```

This closes a module-substitution observable, not a result on advancing the Rule 30 time row.
