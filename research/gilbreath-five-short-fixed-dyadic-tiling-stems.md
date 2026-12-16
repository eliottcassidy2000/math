# Five shorter physical stems for every width-eight tiling prime

The [four-stem construction](https://github.com/eliottcassidy2000/math/blob/277b1dfe1751a4051238e69ec72b6b9836de8bbe/research/gilbreath-all-dyadic-tiling-primes-four-fixed-prefixes.md) covers every early and late dyadic tiling prime, but its longest physical span is 3,254,160. With **five** fixed stems, the same guarantee needs a maximum span of only **378,000**. All full-arm minima are exactly (p−1)/8−1 for the chosen stem, with both first hits and no p-dependent rescaling.

The number 378,000 is sharp **within the pairwise universal product-character collision test specified below**, even if the number of stems is unrestricted; at this span five are necessary. No claim is made about other certificates, about a minimum over arbitrary ratios at each prime, or about consecutive-prime realization.

| Which shape or matching to use | primitive C:K | fixed scale | physical span | ratio of the two extra distances |
|---|---:|---:|---:|---:|
| Early, or late (0,3,2) | 11:842 | 10 | 372240 | 360/343 |
| Late (0,2,3) | 88:37 | 10 | 30360 | 35/32 |
| Late (2,1,0) | 101:86 | 70 | 378000 | 25/21 |
| Late (1,0,3) or (1,3,0) | 241:229 | 10 | 139320 | 81/70 |
| Late (2,0,1) | 79:40 | 70 | 211680 | 56/45 |

For the first row use extra distances 6 and 3, counted backward outside the old full block. The other rows use 3 and 1, 8 and 2, 8 and 3, and 8 and 2, respectively. The first ratio is the old 360/343 identity in a much cheaper physically admissible chart. The complementary late types follow by direct substitution in the log conditions below.

## Why every chosen wheel is exact

The two extra distances collide modulo the top dyadic split. If the prefix has 17 distinct addresses, a cover with n−2 tiles, n=(p−1)/8, must be a disjoint partition of the 8(n−2) holes. Together with the old full tile, its complement is exactly the eight extra prefix addresses. Hence those extras would have to vanish at all three active character levels, requiring eight distinct residues at the top split. The marked collision precludes this. If instead the prefix has fewer than 17 distinct addresses, n−2 tiles are already ruled out by cardinality. Thus small primes need no exceptional collision calculation.

For each chosen primitive stem, the prime factors of K and F=C+5K, and of its fixed scale, are all different from primes in the tiling class (which are 1 mod 8). For example the large factors of the primitive K are 421, 37, 43 and 229, all 5 or 3 mod 8; the large factors of F are 67, 13, 59, 11 and 31, none 1 mod 8. The scales have only factors 2, 5 and 7. Thus the marked prime has K and F units, the old block supplies the whole tile of step −F, and a translated exact tiling with that tile dropped provides n−1 continuations. The scaled stems all have C<3K and C≡K≠0 mod 3, and miss a residue at every prime through 17. For lifting, choose full-phase letters and stationary values at every other relevant prime where K is invertible. At any other prime divisor of physical K, either C is zero too or the prime exceeds 23 and every alternative adds the same full block of at most eight more offsets. Thus it cannot fill the wheel (which would have to have at most 25 addresses). Lift letters high enough for the second strict first hit. This keeps the physical stem unchanged.

## Sharpness of the restricted certificate

Write (A,B,C₀,D) for the exponents of 2,3,5,7 in a reduced ratio of two extra distances. The test requires all other prime exponents to cancel. It certifies the early shape if
```
B+C₀+D=0,
A+2C₀+3D ≡ A+3C₀+2D ≡ 0 mod 4.
```
It certifies a late matching (j,k,l) if A+jB+kC₀+lD=0 and B+C₀+D is even. These conditions come from the early and late log formulas, not from observed prime frequencies. The stem may use a different pair for each shape.

For completeness of the optimization in this test, at physical span at most 378000 the two reduced numerator and denominator integers are at most 378000 and 7-smooth. For two named extra positions i>j, their ratio is a fractional-linear function of C/K on (0,3), so test precisely those smooth fractions between its endpoint values. Invert that function and reduce C,K to coprime primitive integers. Any scale of this primitive pair has at least the dilation obtained by multiplying the distinct primes whose prefix wheels fill (only primes through 17 matter). The replay explores this entire finite set via integer inequalities, and gives precisely six masks at the span cutoff after keeping the least-span stem for each mask. The late type (2,1,0) first becomes available at span 378000. Those six masks require five choices to cover all seven shape types. The listed stems do attain the bound, including the physical lifting requirements, rather than just a primitive-height proxy.

```js
const U=378000,S=new Uint32Array(U+1),E=Array(U+1),R=new Uint32Array(U+1),pr=[2,3,5,7],types=[[0,3,2],[0,2,3],[2,1,0],[1,0,3],[1,3,0],[2,0,1]];
for(let i=2;i<=U;i++)if(!S[i])for(let j=i;j<=U;j+=i)if(!S[j])S[j]=i;
const smooth=[];
for(let i=1;i<=U;i++){let x=i,e=[0,0,0,0],c=1,mask=0;while(x>1){let p=S[x],k=0;while(x%p===0){x/=p;k++;}let t=pr.indexOf(p);if(t<0)c*=p**k;else{e[t]=k;mask|=1<<t;}}E[i]=e;R[i]=c;if(c===1)smooth.push([i,mask]);}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function cov(C,K){
 let X=Array.from({length:8},(_,i)=>(9+i)*C+(40+((i+1)>>1))*K),mask=0,W=[];
 for(let i=1;i<8;i++)for(let j=0;j<i;j++){
  if(R[X[i]]!==R[X[j]])continue;
  const [A,B,C,D]=E[X[i]].map((v,h)=>v-E[X[j]][h]);let M=0;
  if(B+C+D===0&&(A+2*C+3*D)%4===0&&(A+3*C+2*D)%4===0)M|=1;
  if((B+C+D)%2===0)for(let t=0;t<6;t++){const [j,k,l]=types[t];if(A+j*B+k*C+l*D===0)M|=2<<t;}
  if(M){mask|=M;W.push([i+1,j+1,X[i],X[j],M]);}
 }
 return [mask,W];
}
let cand=new Map,keep=new Map();
for(let i=2;i<=8;i++)for(let j=1;j<i;j++){
 let x=8+i,y=40+(i>>1),u=8+j,v=40+(j>>1),lo=Math.min(y/v,(3*x+y)/(3*u+v)),hi=Math.max(y/v,(3*x+y)/(3*u+v));
 const [ln,ld,hn,hd]=y*(3*u+v)<=(3*x+y)*v?[y,v,3*x+y,3*u+v]:[3*x+y,3*u+v,y,v];
 let a=0;
 for(const [q,qm] of smooth){
  while(a<smooth.length&&smooth[a][0]*ld<q*ln)a++;
  for(let b=a;b<smooth.length&&smooth[b][0]*hd<=q*hn;b++){
   const [p,pm]=smooth[b];if(qm&pm)continue;
   let C=p*v-q*y,K=q*x-p*u;
   if(K<0){C=-C;K=-K;}
   if(C<=0||K<=0||C>=3*K)continue;let d=gcd(C,K);C/=d;K/=d;
   if(C%3!==K%3||!(C%3)||16*C+44*K>U)continue;
   const id=C+','+K;if(cand.has(id))continue;cand.set(id,1);
   const [m,w]=cov(C,K);if(!m)continue;
   
let A=[0];for(let j=0;j<16;j++)A.push(A.at(-1)+(j<8?C+(j%2?0:K):C+5*K));
let S=1;for(const p of [2,5,7,11,13,17,19,23])if(p<=17&&new Set(A.map(x=>x%p)).size===p)S*=p;
const z={C,K,m,w,span:16*C+44*K,S,phys:S*(16*C+44*K),edge:S*(C+5*K)};
const old=keep.get(m);if(!old||old.phys>z.phys)keep.set(m,z);
  }
 }
}
const H=[...keep.values()].filter(x=>x.phys<=378000).sort((x,y)=>x.phys-y.phys);
if(JSON.stringify(H.map(x=>[x.C,x.K,x.m,x.S,x.phys]))!=='[[1,4,32,10,1920],[88,37,6,10,30360],[241,229,48,10,139320],[79,40,64,70,211680],[11,842,3,10,372240],[101,86,8,70,378000]]')throw Error(H);
const T=Array(128).fill(Infinity);T[0]=0;
for(const a of H)for(let k=0;k<128;k++)T[k|a.m]=Math.min(T[k|a.m],1+T[k]);
if(T[127]!==5)throw Error(T[127]);
```
